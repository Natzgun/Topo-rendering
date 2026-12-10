#include "topology/medical/TrilinearTubeRadius.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <limits>

namespace topology {
TrilinearTubeRadii trilinearTubeRadii(const TrilinearContourTree &tree,
    const ContourBranches &h, const TrilinearCancellationPaths &paths,
    const TrilinearRadiusOptions &o) {
  if (!tree.nativeSource || tree.lookupParent.size() != tree.nodes.size() ||
      h.nodeBranch.size() != tree.nodes.size() || h.arcBranch.size() != tree.arcs.size() ||
      paths.child.zone >= h.branches.size() || paths.parent.zone >= h.branches.size() ||
      h.branches[paths.child.zone].parent != int(paths.parent.zone))
    throw std::invalid_argument("Tube radius requires matching production tree, hierarchy and paths");
  if (!std::isfinite(o.maximumMm) || !std::isfinite(o.toleranceMm) ||
      o.toleranceMm <= 0 || o.maximumMm <= o.toleranceMm ||
      o.subdivisionDepth > 16 || !o.maxQueries)
    throw std::invalid_argument("Invalid tube radius discretization or budget");
  const auto &source = *tree.nativeSource;
  const TrilinearField field(source);
  for (int j = 0; j < 4; ++j)
    if (!std::isfinite(source.voxelToPatient[3][j]) ||
        source.voxelToPatient[j][3] != (j == 3 ? 1 : 0))
      throw std::invalid_argument("Tube radii require an affine patient transform");
  if (paths.saddle.kind != TrilinearLocationKind::Unresolved && !field.sample(paths.saddle.indexPosition))
    throw std::invalid_argument("Tube saddle outside the original field");
  for (const auto *path : {&paths.child, &paths.parent})
    for (const auto &p : path->points)
      if (!std::isfinite(p.originalHu) || !field.sample(p.indexPosition))
        throw std::invalid_argument("Tube path position outside the original field");
  const glm::dmat3 map(source.voxelToPatient), inverse = glm::inverse(map);
  double inverseNorm2 = 0;
  for (int j = 0; j < 3; ++j) for (int k = 0; k < 3; ++k) {
    if (!std::isfinite(map[j][k]) || !std::isfinite(inverse[j][k]))
      throw std::invalid_argument("Tube radii require a nonsingular finite patient metric");
    inverseNorm2 += inverse[j][k]*inverse[j][k];
  }
  // ||M*x|| >= ||x|| / ||inverse(M)||_F. Conservative under arbitrary shear.
  const double lowerMetric = 1/std::sqrt(inverseNorm2);
  if (!(lowerMetric > 0) || !std::isfinite(lowerMetric))
    throw std::invalid_argument("Unrepresentable patient metric bound");
  // Subdivide each arc once so contour regions become vertices of one tree
  // (nodes, then arcs). A child zone and its parent zone form one connected
  // piece of that tree, so the tree path between two allowed regions stays
  // allowed: path safety needs no walk.
  const unsigned n = tree.nodes.size();
  std::vector<unsigned> zone(n + tree.arcs.size());
  for (unsigned i = 0; i < n; ++i) zone[i] = h.nodeBranch[i];
  for (unsigned i = 0; i < tree.arcs.size(); ++i) zone[n + i] = h.arcBranch[i];
  const auto allowed = [&](unsigned v) {
    return zone[v] == paths.child.zone || zone[v] == paths.parent.zone;
  };
  const auto allowedPath = [&](unsigned a, unsigned b) { return allowed(a) && allowed(b); };
  TrilinearTubeRadii result;
  const auto classify = [&](glm::dvec3 p) {
    if (!(result.queries % 64))
      o.build.checkpoint(TrilinearBuildStage::Cells, result.queries, o.maxQueries);
    if (result.queries == o.maxQueries) {
      result.budgetExceeded = true;
      return unsigned(zone.size());
    }
    ++result.queries;
    const auto region = trilinearProductionSample(tree, p).region;
    if (region.kind == ContourRegion::Kind::Outside)
      throw std::logic_error("Tube-radius subbox left the original field");
    return region.kind == ContourRegion::Kind::Node ? region.index : n + region.index;
  };
  // Dyadic points have exact binary coordinates. Share classifications across
  // balls and binary-radius probes without interpolating discrete region IDs.
  const int resolution = 1 << o.subdivisionDepth;
  for (int j = 0; j < 3; ++j)
    if (source.dimensions[j] - 1 > std::numeric_limits<int>::max()/resolution)
      throw std::length_error("Tube-radius dyadic coordinate capacity exceeded");
  // Hash table of classified dyadic corners: O(1) expected per probe.
  struct KeyHash {
    std::size_t operator()(const std::array<int, 3> &k) const {
      std::uint64_t h = std::uint64_t(unsigned(k[0]))*0x9E3779B97F4A7C15ull;
      h ^= std::uint64_t(unsigned(k[1])) + 0xC2B2AE3D27D4EB4Full + (h << 6) + (h >> 2);
      h ^= std::uint64_t(unsigned(k[2])) + 0x165667B19E3779F9ull + (h << 6) + (h >> 2);
      return std::size_t(h);
    }
  };
  std::unordered_map<std::array<int, 3>, unsigned, KeyHash> corners;
  const auto corner = [&](std::array<int, 3> key) {
    const auto found = corners.find(key);
    if (found != corners.end()) return found->second;
    const auto owner = classify(glm::dvec3(key[0], key[1], key[2])/double(resolution));
    if (!result.budgetExceeded) corners.emplace(key, owner);
    return owner;
  };
  const auto safeBall = [&](glm::dvec3 center, double radius) {
    const auto visit = [&](auto &&self, std::array<int, 3> low, int width) -> bool {
      const glm::dvec3 a(low[0]/double(resolution), low[1]/double(resolution), low[2]/double(resolution));
      const glm::dvec3 b = a + double(width)/resolution;
      const auto distance = glm::max(glm::max(a - center, center - b), glm::dvec3(0));
      if (glm::length(distance)*lowerMetric > radius) return true;
      std::array<unsigned, 8> owners;
      for (unsigned i = 0; i < 8; ++i) {
        auto key = low;
        for (int j = 0; j < 3; ++j) if (i & (1 << j)) key[j] += width;
        owners[i] = corner(key);
        if (result.budgetExceeded) return false;
      }
      bool safe = allowed(owners[0]);
      for (unsigned i = 1; i < 8 && safe; ++i) safe = allowedPath(owners[0], owners[i]);
      if (safe) return true;
      if (width == 1) return false; // Unresolved is an obstacle, not empty space.
      for (unsigned i = 0; i < 8; ++i) {
        auto next = low;
        for (int j = 0; j < 3; ++j) if (i & (1 << j)) next[j] += width/2;
        if (!self(self, next, width/2)) return false;
      }
      return true;
    };
    const double reach = radius/lowerMetric;
    const auto last = source.dimensions - 2;
    const auto low = glm::ivec3(glm::floor(glm::clamp(center - reach, glm::dvec3(0), glm::dvec3(last))));
    const auto high = glm::ivec3(glm::floor(glm::clamp(center + reach, glm::dvec3(0), glm::dvec3(last))));
    for (int z = low.z; z <= high.z; ++z) for (int y = low.y; y <= high.y; ++y)
      for (int x = low.x; x <= high.x; ++x) {
        o.build.checkpoint(TrilinearBuildStage::Cells, result.queries, o.maxQueries);
        if (!visit(visit, {x*resolution, y*resolution, z*resolution}, resolution)) return false;
      }
    return true;
  };
  const auto clearance = [&](glm::dvec3 center, double maximum) {
    double low = 0, high = maximum;
    if (safeBall(center, high)) return high;
    while (!result.budgetExceeded && high - low > o.toleranceMm) {
      const double mid = (low + high)/2;
      if (safeBall(center, mid)) low = mid;
      else high = mid;
    }
    return low; // Only the last fully checked safe radius is returned.
  };
  if (paths.saddle.kind == TrilinearLocationKind::Unresolved) return result;
  result.baseMm = clearance(paths.saddle.indexPosition, o.maximumMm);
  const auto radii = [&](const auto &path, auto &out) {
    if (path.points.size() < 2) return;
    const double start = path.points.front().originalHu;
    const double extent = path.points.back().originalHu - start;
    if (!std::isfinite(extent) || extent == 0) return;
    for (const auto &p : path.points) {
      if (!field.sample(p.indexPosition))
        throw std::invalid_argument("Tube path position outside the original field");
      const double taper = std::clamp(1 - (p.originalHu - start)/extent, 0., 1.);
      out.push_back(taper == 0 ? 0 : clearance(p.indexPosition, taper*result.baseMm));
      if (result.budgetExceeded) return;
    }
  };
  radii(paths.child, result.childMm);
  if (!result.budgetExceeded) radii(paths.parent, result.parentMm);
  if (result.budgetExceeded) return result;
  const auto intervals = [&](const auto &path, auto &out) {
    if (out.size() < 2) return false;
    for (std::size_t i = 1; i < out.size(); ++i) {
      const auto &a = path.points[i - 1], &b = path.points[i];
      const auto center = (a.indexPosition + b.indexPosition)*.5;
      const double halfLength = glm::length(map*(a.indexPosition - b.indexPosition))*.5;
      bool certified = false;
      for (unsigned attempt = 0; attempt < 16 && !result.budgetExceeded; ++attempt) {
        if (safeBall(center, halfLength + std::max(out[i - 1], out[i]))) {
          certified = true; break;
        }
        out[i - 1] *= .5; out[i] *= .5;
      }
      if (!certified) return false;
    }
    return true;
  };
  const bool childSafe = intervals(paths.child, result.childMm);
  const bool parentSafe = !result.budgetExceeded && intervals(paths.parent, result.parentMm);
  if (!result.childMm.empty() && !result.parentMm.empty()) {
    const double shared = std::min(result.childMm.front(), result.parentMm.front());
    result.childMm.front() = shared; result.parentMm.front() = shared;
  }
  result.interpolatedIntervalsSafe = childSafe && parentSafe && !result.budgetExceeded;
  return result;
}
} // namespace topology
