#include "topology/medical/TrilinearContourTree.hpp"
#include "../src/medical/TrilinearExact.hpp"
#include <algorithm>
#include <iostream>
#include <map>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition) throw std::runtime_error(message);
}
void check(const MedicalVolume &source, bool lookup = false) {
  const auto production = trilinearProductionTree(source);
  const auto reference = trilinearContourTree(TrilinearField(source));
  require(production.nodes.size() == reference.nodes.size() && production.arcs.size() == reference.arcs.size(),
          "Production and reference reduced contour tree sizes disagree");
  require(production.complex.vertexNodes.empty() && production.complex.nodes.empty(),
          "Production construction materialized reference event bands");
  std::vector<unsigned> aDegree(production.nodes.size()), bDegree(reference.nodes.size());
  for (const auto &arc : production.arcs) { ++aDegree[arc.from]; ++aDegree[arc.to]; }
  for (const auto &arc : reference.arcs) { ++bDegree[arc.from]; ++bDegree[arc.to]; }
  const auto signatures = [](const auto &tree, const auto &degrees) {
    std::vector<std::pair<TrilinearCriticalValue, unsigned>> result;
    for (unsigned i = 0; i < tree.nodes.size(); ++i) result.emplace_back(tree.nodes[i].value, degrees[i]);
    std::sort(result.begin(), result.end(), [](const auto &a, const auto &b) {
      const int sign = compareTrilinearCriticalValues(a.first, b.first);
      return sign ? sign < 0 : a.second < b.second;
    });
    return result;
  };
  const auto a = signatures(production, aDegree), b = signatures(reference, bDegree);
  for (unsigned i = 0; i < a.size(); ++i)
    require(compareTrilinearCriticalValues(a[i].first, b[i].first) == 0 && a[i].second == b[i].second,
            "Production and reference critical node signatures disagree");
  std::map<std::pair<int, unsigned>, std::pair<int, unsigned>> forward, backward;
  for (unsigned i = 0; i < source.density.size(); ++i) {
    const auto x = production.vertexRegions[i], y = reference.vertexRegions[i];
    const auto from = std::make_pair(int(x.kind), x.index), to = std::make_pair(int(y.kind), y.index);
    require(x.kind == y.kind && x.kind != ContourRegion::Kind::Outside,
            "Production and reference native ownership kinds disagree");
    const auto p = forward.emplace(from, to), q = backward.emplace(to, from);
    require((p.second || p.first->second == to) && (q.second || q.first->second == from),
            "Production and reference native contour ownership partitions disagree");
  }
  for (unsigned cut = 1; cut + 1 < reference.complex.cuts.size(); ++cut) {
    const TrilinearCriticalValue level{reference.complex.cuts[cut], 0, 0};
    unsigned crossings = 0;
    for (const auto &arc : production.arcs)
      crossings += compareTrilinearCriticalValues(production.nodes[arc.from].value, level) < 0 &&
                   compareTrilinearCriticalValues(level, production.nodes[arc.to].value) < 0;
    const auto exact = trilinearBandComponents(TrilinearField(source), level.a, level.a);
    require(crossings == exact.count, "Production arcs disagree with exact global isosurface components");
  }
  if (lookup) for (int z = 1; z < 4; ++z) for (int y = 1; y < 4; ++y) for (int x = 1; x < 4; ++x) {
    const glm::dvec3 position = glm::dvec3(x, y, z)*glm::dvec3(source.dimensions - 1)/4.;
    const auto p = trilinearProductionSample(production, position);
    const auto q = trilinearTreeSample(reference, TrilinearField(source), position);
    require(p.value == q.value && p.region.kind == q.region.kind,
            "Algorithm 1 production lookup disagrees with exact band lookup");
    const auto from = std::make_pair(int(p.region.kind), p.region.index);
    const auto to = std::make_pair(int(q.region.kind), q.region.index);
    const auto a = forward.emplace(from, to), b = backward.emplace(to, from);
    require((a.second || a.first->second == to) && (b.second || b.first->second == from),
            "Continuous production/reference contour partitions disagree");
  }
  require(trilinearProductionSample(production, {-1, 0, 0}).region.kind == ContourRegion::Kind::Outside,
          "Production lookup extrapolated outside the native CT box");
}
} // namespace
int main() {
  try {
    for (unsigned code = 0; code < 256; ++code) {
      MedicalVolume source; source.dimensions = {2, 2, 2};
      for (unsigned i = 0; i < 8; ++i) source.density.push_back((code >> i) & 1);
      check(source, code % 31 == 0);
    }
    for (int axis = 0; axis < 3; ++axis) for (unsigned seed = 0; seed < 8; ++seed) {
      MedicalVolume source; source.dimensions = {2, 2, 2}; source.dimensions[axis] = 3;
      unsigned state = 1847u + seed*83u;
      for (unsigned i = 0; i < 12; ++i) {
        state = state*1664525u + 1013904223u;
        source.density.push_back(int((state >> 16) % 7) - 3);
      }
      check(source, seed == 0);
    }
    MedicalVolume constant; constant.dimensions = {3, 3, 3}; constant.density.assign(27, -1024);
    check(constant);
    MedicalVolume fractional;
    fractional.dimensions = {3, 2, 2};
    fractional.density = {-.375f, .125f, .875f, .625f, -.625f, .25f,
                          .75f, -.25f, -.125f, .5f, -.875f, .375f};
    fractional.voxelToPatient[0][0] = -2;
    fractional.voxelToPatient[1][1] = 3;
    fractional.voxelToPatient[2][2] = 5;
    fractional.voxelToPatient[1][0] = 1;
    check(fractional, true);
    TrilinearBuildOptions options;
    options.maxSweepBytes = 1;
    bool refused = false;
    try { trilinearProductionTree(constant, options); }
    catch (const std::length_error &) { refused = true; }
    require(refused, "Sweep budget was ignored");
    options.maxSweepBytes = 1024*1024;
    bool cancel = false, cancelled = false;
    options.cancelled = [&] { return cancel; };
    options.progress = [&](auto p) { if (p.stage == TrilinearBuildStage::Join) cancel = true; };
    try { trilinearProductionTree(constant, options); }
    catch (const TrilinearBuildCancelled &) { cancelled = true; }
    require(cancelled, "Join/split sweep ignored cancellation");
    std::cout << "PASS implicit graph contour trees, plateau contraction, ownership and independent cut components\n";
  } catch (const std::exception &error) { std::cerr << "FAIL: " << error.what() << '\n'; return 1; }
}
