#include "topology/medical/TrilinearExploration.hpp"
#include "TrilinearExact.hpp"
#include "TrilinearFilter.hpp"
#include "TrilinearNativeMeasures.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <future>
#include <thread>
#include <numeric>
#include <unordered_map>

namespace topology {
namespace {
// Reporting/pruning metric only: exact comparisons refine a rational enclosure
// to long-double relative precision. No approximation decides field topology.
long double distance(const TrilinearCriticalValue &x, const TrilinearCriticalValue &y) {
  using namespace detail;
  if ((x.b == 0 || x.d == 0) && (y.b == 0 || y.d == 0)) {
    // The exact difference already carries the order: one subtraction, one rounding.
    const Rational difference = abs(Rational(x.a - y.a));
    if (difference == 0) return 0;
    const long double result = difference.convert_to<long double>();
    if (result <= 0 || !std::isfinite(result))
      throw std::range_error("Branch metric is outside long-double range");
    return result;
  }
  const int order = compare(x, y);
  if (order == 0) return 0;
  const auto &a = order > 0 ? x : y, &b = order > 0 ? y : x;
  // Binary64 enclosures decide most bisection comparisons; undecided ones use
  // the exact predicate, so every sign, hence the result, is unchanged.
  const auto radical = [](const TrilinearCriticalValue &v) {
    return v.b == 0 || v.d == 0 ? Interval{} : enclose(v.b)*squareRoot(enclose(v.d));
  };
  const Interval left = enclose(a.a) + radical(a), shift = radical(b);
  Rational low = 0, high = a.a + abs(a.b)*(a.d + 1) - b.a + abs(b.b)*(b.d + 1);
  for (;;) {
    const long double l = low.convert_to<long double>(), h = high.convert_to<long double>();
    if (std::isfinite(h) && h > 0 && h - l <= 8*std::numeric_limits<long double>::epsilon()*h)
      return l/2 + h/2;
    if (h == 0) throw std::range_error("Branch metric is below long-double range");
    const Rational middle = (low + high)/2;
    const Rational candidate = b.a + middle;
    const Interval right = enclose(candidate) + shift;
    const int sign = left.high < right.low ? -1 : left.low > right.high ? 1
                                                 : compare(a, {candidate, b.b, b.d});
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
template <class Height>
std::vector<ContourPruningCost> pruningCosts(const TrilinearContourTree &tree,
    const MedicalVolume &source, TrilinearBranchCriterion criterion,
    std::size_t budget, const TrilinearBuildOptions &options, Height signedHeight) {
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
    const long double height = signedHeight(target) - origin;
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
// Exact height ranks and memoized exact metrics of the tree nodes. Every value
// equals the uncached computation; only repeated exact arithmetic is avoided.
struct TrilinearExploration::Metric {
  const TrilinearContourTree &tree;
  std::vector<unsigned> rank; // Equal only for equal exact heights.
  std::vector<long double> heights;
  std::unordered_map<std::uint64_t, long double> pairs;
  explicit Metric(const TrilinearContourTree &t)
      : tree(t), rank(t.nodes.size()), heights(t.nodes.size()) {
    const auto n = tree.nodes.size();
    std::vector<unsigned> order(n);
    std::iota(order.begin(), order.end(), 0u);
    const auto exactLess = [&](unsigned a, unsigned b) {
      return compareTrilinearCriticalValues(tree.nodes[a].value, tree.nodes[b].value) < 0;
    };
    // Production and reference nodes are created in height order: verify with
    // n-1 comparisons and sort only if a caller supplies another order.
    bool sorted = true;
    for (std::size_t i = 1; i < n && sorted; ++i) sorted = !exactLess(order[i], order[i - 1]);
    if (!sorted) std::stable_sort(order.begin(), order.end(), exactLess);
    for (std::size_t i = 1; i < n; ++i)
      rank[order[i]] = rank[order[i - 1]] + (exactLess(order[i - 1], order[i]) ? 1 : 0);
    // Signed heights are independent exact computations (irrational body
    // saddles need a bisection each): evaluate them on a few workers.
    const unsigned workers = std::max(1u, std::min(8u, std::thread::hardware_concurrency()));
    std::vector<std::future<void>> pending;
    for (unsigned w = 0; w < workers; ++w)
      pending.push_back(std::async(std::launch::async, [&, w] {
        for (std::size_t i = w; i < n; i += workers) {
          const auto &value = tree.nodes[i].value;
          heights[i] = detail::compare(value, {0, 0, 0})*distance(value, {0, 0, 0});
        }
      }));
    for (auto &worker : pending) worker.get();
  }
  bool less(unsigned a, unsigned b) const { return rank[a] < rank[b]; }
  long double between(unsigned a, unsigned b) {
    if (a > b) std::swap(a, b); // The metric is symmetric.
    const auto key = std::uint64_t(a) << 32 | b;
    if (const auto found = pairs.find(key); found != pairs.end()) return found->second;
    const auto result = distance(tree.nodes[a].value, tree.nodes[b].value);
    pairs.emplace(key, result);
    return result;
  }
  // Signed HU of a node: sign times the exact distance to zero.
  long double height(unsigned n) const { return heights[n]; }
};
TrilinearExploration::TrilinearExploration(const TrilinearContourTree &tree,
    const MedicalVolume &source, std::size_t maxAncestorAccumulations,
    const TrilinearBuildOptions &options, TrilinearBranchCriterion construction)
    : TrilinearExploration(tree, source, maxAncestorAccumulations, options, construction,
                           Metric(tree)) {}
TrilinearExploration::TrilinearExploration(const TrilinearContourTree &tree,
    const MedicalVolume &source, std::size_t maxAncestorAccumulations,
    const TrilinearBuildOptions &options, TrilinearBranchCriterion construction, Metric &&metric)
    : constructionCriterion(construction),
      hierarchy(trilinearOrderingGraph(tree), [&](unsigned a, unsigned b) {
        return metric.between(a, b);
      }, [&](unsigned a, unsigned b) {
        return metric.less(a, b);
      }, [&] {
        options.checkpoint(TrilinearBuildStage::Measures, 0, 2*source.density.size());
      }, pruningCosts(tree, source, construction, maxAncestorAccumulations, options,
                      [&](unsigned n) { return metric.height(n); })) {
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
    measures[b].persistenceHu = metric.between(branch.extremum, branch.saddle);
  }
  if (tree.nativeSource) {
    std::vector<long double> attachments(measures.size());
    for (unsigned b = 0; b < attachments.size(); ++b)
      attachments[b] = metric.height(hierarchy.branches[b].saddle);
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
