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
    const TrilinearBuildOptions &options)
    : hierarchy(trilinearOrderingGraph(tree), [&](unsigned a, unsigned b) {
        return distance(tree.nodes[a].value, tree.nodes[b].value);
      }, [&](unsigned a, unsigned b) {
        return compareTrilinearCriticalValues(tree.nodes[a].value, tree.nodes[b].value) < 0;
      }, [&] {
        options.checkpoint(TrilinearBuildStage::Measures, 0, 2*source.density.size());
      }) {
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
