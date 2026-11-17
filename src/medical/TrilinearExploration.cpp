#include "topology/medical/TrilinearExploration.hpp"
#include "TrilinearExact.hpp"
#include "TrilinearNativeMeasures.hpp"
#include <algorithm>
#include <cmath>

namespace topology {
namespace {
// Reporting/pruning metric only: exact comparisons refine a rational enclosure
// to long-double relative precision. No approximation decides field topology.
long double distance(TrilinearCriticalValue a, TrilinearCriticalValue b) {
  using namespace detail;
  const int order = compare(a, b);
  if (order == 0) return 0;
  if (order < 0) std::swap(a, b);
  if ((a.b == 0 || a.d == 0) && (b.b == 0 || b.d == 0)) {
    const long double result = Rational(a.a - b.a).convert_to<long double>();
    if (result <= 0 || !std::isfinite(result))
      throw std::range_error("Branch metric is outside long-double range");
    return result;
  }
  Rational low = 0, high = a.a + abs(a.b)*(a.d + 1) - b.a + abs(b.b)*(b.d + 1);
  for (;;) {
    const long double l = low.convert_to<long double>(), h = high.convert_to<long double>();
    if (std::isfinite(h) && h > 0 && h - l <= 8*std::numeric_limits<long double>::epsilon()*h)
      return l/2 + h/2;
    if (h == 0) throw std::range_error("Branch metric is below long-double range");
    const Rational middle = (low + high)/2;
    const int sign = compare(a, {Rational(b.a + middle), b.b, b.d});
    if (sign == 0) {
      const long double result = middle.convert_to<long double>();
      if (result <= 0 || !std::isfinite(result))
        throw std::range_error("Branch metric is outside long-double range");
      return result;
    }
    if (sign > 0) low = middle; else high = middle;
  }
}
long double score(const TrilinearBranchMeasures &m, TrilinearBranchCriterion criterion) {
  switch (criterion) {
  case TrilinearBranchCriterion::Persistence: return m.persistenceHu;
  case TrilinearBranchCriterion::SampleSupportVolume: return m.subtreeVolumeMm3;
  case TrilinearBranchCriterion::SampleSupportHypervolume: return m.subtreeHypervolumeHuMm3;
  }
  throw std::invalid_argument("Unknown trilinear branch criterion");
}
// Equivalent cut-component accumulation for Carr's Combine/Remove/Invert:
// a tree arc separates two regions; include its native support on either side
// when evaluating the cost at the opposite endpoint. Keeping both directions
// matters for nested split/join saddles. No labels participate.
std::vector<ContourPruningCost> pruningCosts(const TrilinearContourTree &tree,
    const MedicalVolume &source, TrilinearBranchCriterion criterion,
    std::size_t budget, const TrilinearBuildOptions &options) {
  if (criterion == TrilinearBranchCriterion::Persistence) return {};
  if (criterion != TrilinearBranchCriterion::SampleSupportVolume &&
      criterion != TrilinearBranchCriterion::SampleSupportHypervolume)
    throw std::invalid_argument("Unknown hierarchy construction criterion");
  if (source.dimensions != tree.complex.dimensions ||
      source.density.size() != tree.vertexRegions.size() ||
      (tree.nativeSource && tree.nativeSource != &source))
    throw std::invalid_argument("Pruning costs require the original tree source grid");
  if (source.density.size() > budget)
    throw std::length_error("Geometric pruning costs exceed native sample budget");
  for (int c = 0; c < 4; ++c)
    for (int r = 0; r < 4; ++r)
      if (!std::isfinite(source.voxelToPatient[c][r]))
        throw std::invalid_argument("Nonfinite patient affine");
  const long double voxel = std::abs(glm::determinant(glm::dmat3(source.voxelToPatient)));
  if (!std::isfinite(voxel) || voxel <= 0 || source.voxelToPatient[0][3] != 0 ||
      source.voxelToPatient[1][3] != 0 || source.voxelToPatient[2][3] != 0 ||
      source.voxelToPatient[3][3] != 1)
    throw std::invalid_argument("Pruning costs require a nonsingular affine in millimetres");
  struct Moment {
    long double volume = 0, integral = 0;
    Moment &operator+=(const Moment &b) {
      volume += b.volume; integral += b.integral; return *this;
    }
    Moment operator-(const Moment &b) const {
      return {volume - b.volume, integral - b.integral};
    }
  };
  std::vector<Moment> nodes(tree.nodes.size()), arcs(tree.arcs.size());
  // Shift the integral to reduce cancellation for a large common HU offset.
  const long double origin = source.density.empty() ? 0 : source.density.front();
  const auto dims = source.dimensions;
  for (std::size_t i = 0; i < source.density.size(); ++i) {
    if (!(i % 4096)) options.checkpoint(TrilinearBuildStage::Measures, i, source.density.size());
    if (!std::isfinite(source.density[i]))
      throw std::invalid_argument("Nonfinite HU in geometric pruning costs");
    if (!tree.nativeSource &&
        detail::compare({detail::binary(source.density[i]), 0, 0},
            tree.complex.nodes[tree.complex.vertexNodes[i]].value) != 0)
      throw std::invalid_argument("Native HU changed after constructing the tree");
    const int p[]{int(i % dims.x), int((i / dims.x) % dims.y),
                  int(i / (std::size_t(dims.x)*dims.y))};
    long double weight = voxel;
    for (int axis = 0; axis < 3; ++axis)
      if (!p[axis] || p[axis] == dims[axis] - 1) weight /= 2;
    const auto region = tree.vertexRegions[i];
    if (region.kind == ContourRegion::Kind::Outside)
      throw std::logic_error("Native support outside the contour tree");
    auto &m = region.kind == ContourRegion::Kind::Node
        ? nodes.at(region.index) : arcs.at(region.index);
    m += {weight, weight*(source.density[i] - origin)};
  }
  constexpr unsigned absent = std::numeric_limits<unsigned>::max();
  std::vector<std::vector<std::pair<unsigned, unsigned>>> adjacent(nodes.size());
  for (unsigned e = 0; e < arcs.size(); ++e) {
    const auto &arc = tree.arcs[e];
    adjacent.at(arc.from).emplace_back(arc.to, e);
    adjacent.at(arc.to).emplace_back(arc.from, e);
  }
  std::vector<unsigned> parent(nodes.size(), absent), parentArc(nodes.size(), absent),
      root(nodes.size()), order;
  for (unsigned start = 0; start < nodes.size(); ++start) {
    if (parent[start] != absent) continue;
    parent[start] = start; root[start] = start;
    std::vector<unsigned> pending{start};
    while (!pending.empty()) {
      const unsigned n = pending.back(); pending.pop_back(); order.push_back(n);
      if (!(order.size() % 4096)) options.checkpoint(TrilinearBuildStage::Measures, 0, nodes.size());
      for (const auto &[other, e] : adjacent[n]) {
        if (e == parentArc[n]) continue;
        if (parent[other] != absent)
          throw std::invalid_argument("Geometric pruning requires a forest");
        parent[other] = n; parentArc[other] = e; root[other] = start;
        pending.push_back(other);
      }
    }
  }
  for (auto it = order.rbegin(); it != order.rend(); ++it) {
    const unsigned n = *it;
    if (parent[n] != n) {
      nodes[parent[n]] += nodes[n];
      nodes[parent[n]] += arcs[parentArc[n]];
    }
  }
  const auto cost = [&](Moment m, unsigned target) {
    if (criterion == TrilinearBranchCriterion::SampleSupportVolume)
      return std::max(0.L, m.volume);
    const auto &value = tree.nodes[target].value;
    const long double height = detail::compare(value, {0, 0, 0})*
        distance(value, {0, 0, 0}) - origin;
    // Carr section 4.1: |sum(w*f) - h*sum(w)|, a signed Riemann
    // integral's magnitude, NOT sum(w*|f-h|) used by the display filter.
    return std::abs(m.integral - height*m.volume);
  };
  std::vector<ContourPruningCost> result(arcs.size());
  for (unsigned n : order) if (parent[n] != n) {
    const unsigned e = parentArc[n], p = parent[n];
    Moment childSide = nodes[n]; childSide += arcs[e];
    const long double towardParent = cost(childSide, p);
    const long double towardChild = cost(nodes[root[n]] - nodes[n], n);
    result[e] = tree.arcs[e].from == p
        ? ContourPruningCost{towardParent, towardChild}
        : ContourPruningCost{towardChild, towardParent};
  }
  return result;
}
} // namespace
Graph trilinearOrderingGraph(const TrilinearContourTree &tree) {
  Graph graph;
  for (const auto &node : tree.nodes) {
    GraphNode n; n.position.y = node.batch; graph.nodes.push_back(n);
  }
  for (const auto &arc : tree.arcs) graph.edges.push_back({arc.from, arc.to, {}});
  return graph;
}
TrilinearExploration::TrilinearExploration(const TrilinearContourTree &tree,
    const MedicalVolume &source, std::size_t maxAncestorAccumulations,
    const TrilinearBuildOptions &options, TrilinearBranchCriterion construction)
    : constructionCriterion(construction),
      hierarchy(trilinearOrderingGraph(tree), [&](unsigned a, unsigned b) {
        return distance(tree.nodes[a].value, tree.nodes[b].value);
      }, [&](unsigned a, unsigned b) {
        return compareTrilinearCriticalValues(tree.nodes[a].value, tree.nodes[b].value) < 0;
      }, [&] {
        options.checkpoint(TrilinearBuildStage::Measures, 0, 2*source.density.size());
      }, pruningCosts(tree, source, construction, maxAncestorAccumulations, options)) {
  if (source.dimensions != tree.complex.dimensions || source.density.size() != tree.vertexRegions.size())
    throw std::invalid_argument("Branch measures require the original tree source grid");
  if (tree.nativeSource && tree.nativeSource != &source)
    throw std::invalid_argument("Production branch measures require the unchanged borrowed source");
  for (int c = 0; c < 4; ++c)
    for (int r = 0; r < 4; ++r)
      if (!std::isfinite(source.voxelToPatient[c][r]))
        throw std::invalid_argument("Nonfinite patient affine");
  const long double voxel = std::abs(glm::determinant(glm::dmat3(source.voxelToPatient)));
  if (!std::isfinite(voxel) || voxel <= 0 || source.voxelToPatient[0][3] != 0 ||
      source.voxelToPatient[1][3] != 0 || source.voxelToPatient[2][3] != 0 || source.voxelToPatient[3][3] != 1)
    throw std::invalid_argument("Branch measures require a nonsingular affine in millimetres");
  const auto dims = source.dimensions;
  domainVolumeMm3 = voxel*(dims.x - 1)*(dims.y - 1)*(dims.z - 1);
  measures.resize(hierarchy.branches.size());
  nativeBranch.resize(source.density.size());
  for (unsigned b = 0; b < measures.size(); ++b) {
    const auto &branch = hierarchy.branches[b];
    measures[b].persistenceHu = distance(tree.nodes[branch.extremum].value, tree.nodes[branch.saddle].value);
  }
  if (tree.nativeSource) {
    std::vector<long double> attachments(measures.size());
    for (unsigned b = 0; b < attachments.size(); ++b) {
      const auto &value = tree.nodes[hierarchy.branches[b].saddle].value;
      const int sign = detail::compare(value, {0, 0, 0});
      attachments[b] = sign*distance(value, {0, 0, 0});
    }
    detail::trilinearNativeMeasures(tree, source, hierarchy, measures, nativeBranch,
        attachments, voxel, maxAncestorAccumulations, options);
    return;
  }
  std::size_t visits = 0;
  for (std::size_t i = 0; i < source.density.size(); ++i) {
    const auto value = detail::binary(source.density[i]);
    if (detail::compare({value, 0, 0}, tree.complex.nodes[tree.complex.vertexNodes[i]].value) != 0)
      throw std::invalid_argument("Native HU changed after constructing the tree");
    const glm::ivec3 p(i % dims.x, (i / dims.x) % dims.y, i / (std::size_t(dims.x)*dims.y));
    long double weight = voxel;
    for (int a = 0; a < 3; ++a) if (p[a] == 0 || p[a] == dims[a] - 1) weight /= 2;
    const unsigned owner = nativeBranch[i] = hierarchy.owner(tree.vertexRegions[i]);
    for (int b = owner; b >= 0; b = hierarchy.branches[b].parent) {
      if (visits++ >= maxAncestorAccumulations)
        throw std::length_error("Branch measures exceed ancestor-accumulation budget");
      auto &m = measures[b];
      const auto attachment = tree.nodes[hierarchy.branches[b].saddle].value;
      const auto hyper = weight*distance({value, 0, 0}, attachment);
      m.subtreeVolumeMm3 += weight; m.subtreeHypervolumeHuMm3 += hyper;
      if (unsigned(b) == owner) { m.ownVolumeMm3 += weight; m.ownHypervolumeHuMm3 += hyper; }
    }
  }
}
std::vector<unsigned> TrilinearExploration::representatives(
    TrilinearBranchCriterion criterion, long double threshold) const {
  if (!std::isfinite(threshold) || threshold < 0)
    throw std::invalid_argument("Branch threshold must be finite and nonnegative");
  std::vector<unsigned> result(measures.size());
  for (std::size_t i = measures.size(); i-- > 0;) {
    const int p = hierarchy.branches[i].parent;
    result[i] = p >= 0 && (score(measures[i], criterion) < threshold || result[p] != unsigned(p))
        ? result[p] : unsigned(i);
  }
  return result;
}
unsigned TrilinearExploration::parentOrSelf(unsigned branch) const {
  const int p = hierarchy.branches.at(branch).parent;
  return p < 0 ? branch : unsigned(p);
}
std::vector<unsigned> TrilinearExploration::selectNative(unsigned branch, bool includeDescendants) const {
  std::vector<bool> selected(hierarchy.branches.size());
  selected.at(branch) = true;
  if (includeDescendants)
    // Parents follow children in the pruning order.
    for (std::size_t i = selected.size(); i-- > 0;) {
      const int parent = hierarchy.branches[i].parent;
      if (parent >= 0 && selected[parent]) selected[i] = true;
    }
  std::vector<unsigned> ids;
  for (unsigned i = 0; i < nativeBranch.size(); ++i)
    if (selected[nativeBranch[i]]) ids.push_back(i);
  return ids;
}
} // namespace topology
