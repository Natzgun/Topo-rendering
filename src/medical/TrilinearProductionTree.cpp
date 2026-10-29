#include "topology/medical/TrilinearContourTree.hpp"
#include "TrilinearImplicitGraph.hpp"
#include <algorithm>
#include <numeric>

namespace topology {
namespace {
using Id = detail::TrilinearImplicitGraph::Id;
constexpr Id absent = detail::TrilinearImplicitGraph::absent;
struct CompactTree {
  std::vector<Id> parent, children, childXor;
  explicit CompactTree(std::size_t n) : parent(n, absent), children(n), childXor(n) {}
  void attach(Id child, Id p) {
    parent[child] = p;
    ++children[p];
    childXor[p] ^= child;
  }
  void detach(Id child) {
    const auto p = parent[child];
    if (p != absent) { --children[p]; childXor[p] ^= child; }
    parent[child] = absent;
  }
  void erase(Id node) {
    if (children[node] > 1) throw std::logic_error("Cannot splice a branching merge-tree node");
    const Id p = parent[node], child = children[node] ? childXor[node] : absent;
    if (child != absent) detach(child);
    detach(node);
    if (p != absent && child != absent) attach(child, p);
  }
};
struct DisjointSet {
  std::vector<Id> parent;
  explicit DisjointSet(std::size_t n) : parent(n) { std::iota(parent.begin(), parent.end(), 0); }
  Id root(Id node) {
    while (parent[node] != node) { parent[node] = parent[parent[node]]; node = parent[node]; }
    return node;
  }
};
CompactTree sweep(const detail::TrilinearImplicitGraph &graph, const std::vector<Id> &order,
    bool reverse, const TrilinearBuildOptions &options) {
  const auto n = graph.size();
  CompactTree result(n);
  DisjointSet sets(n);
  std::vector<bool> active(n);
  const auto stage = reverse ? TrilinearBuildStage::Split : TrilinearBuildStage::Join;
  for (std::size_t i = 0; i < n; ++i) {
    if (!(i % 4096)) options.checkpoint(stage, i, n);
    const Id node = order[reverse ? n - 1 - i : i];
    active[node] = true;
    graph.neighbors(node, [&](Id neighbor) {
      if (!active[neighbor]) return;
      const Id component = sets.root(neighbor);
      if (component == node) return;
      result.attach(component, node);
      sets.parent[component] = node;
    });
  }
  options.checkpoint(stage, n, n);
  return result;
}
std::vector<std::array<Id, 2>> combine(CompactTree join, CompactTree split,
    const TrilinearBuildOptions &options) {
  const auto n = join.parent.size();
  std::vector<bool> alive(n, true), queued(n);
  // A stack avoids a queue whose stale duplicate entries grow with edge count.
  std::vector<Id> pending;
  const auto enqueue = [&](Id node) {
    if (node != absent && alive[node] && !queued[node]) { pending.push_back(node); queued[node] = true; }
  };
  for (Id node = 0; node < n; ++node) enqueue(node);
  std::vector<std::array<Id, 2>> edges;
  edges.reserve(n - 1);
  std::size_t removed = 0;
  while (!pending.empty()) {
    const Id node = pending.back(); pending.pop_back(); queued[node] = false;
    if (!alive[node]) continue;
    CompactTree *primary = nullptr;
    if (!join.children[node] && join.parent[node] != absent && split.children[node] <= 1) primary = &join;
    else if (!split.children[node] && split.parent[node] != absent && join.children[node] <= 1) primary = &split;
    else if (join.parent[node] == absent && split.parent[node] == absent &&
             !join.children[node] && !split.children[node]) {
      alive[node] = false; ++removed; continue;
    }
    if (!primary) continue;
    edges.push_back({node, primary->parent[node]});
    const std::array<Id, 4> affected{join.parent[node], split.parent[node],
        join.children[node] ? join.childXor[node] : absent,
        split.children[node] ? split.childXor[node] : absent};
    join.erase(node); split.erase(node);
    alive[node] = false; ++removed;
    for (Id neighbor : affected) enqueue(neighbor);
    if (!(removed % 4096)) options.checkpoint(TrilinearBuildStage::Combine, removed, n);
  }
  if (removed != n || edges.size() + 1 != n)
    throw std::logic_error("Compact trilinear join/split combination failed");
  options.checkpoint(TrilinearBuildStage::Combine, n, n);
  return edges;
}
} // namespace
TrilinearContourTree trilinearProductionTree(const MedicalVolume &source,
    const TrilinearBuildOptions &options) {
  auto graph = detail::trilinearImplicitGraph(source, options);
  const auto n = graph.size();
  // Conservative container allowance for sweeps, combination and reduction.
  // Exact event arithmetic and the borrowed CT are accounted separately from it.
  if (n > options.maxSweepBytes/96)
    throw std::length_error("Trilinear sweep container budget exceeded");
  std::vector<Id> order(n);
  std::iota(order.begin(), order.end(), 0);
  options.checkpoint(TrilinearBuildStage::Order, 0, n);
  std::size_t comparisons = 0;
  std::sort(order.begin(), order.end(), [&](Id a, Id b) {
    if (!(++comparisons % 65536)) options.checkpoint(TrilinearBuildStage::Order, 0, n);
    const int sign = graph.compare(a, b);
    return sign ? sign < 0 : a < b;
  });
  options.checkpoint(TrilinearBuildStage::Order, n, n);
  auto join = sweep(graph, order, false, options);
  auto split = sweep(graph, order, true, options);
  auto edges = combine(std::move(join), std::move(split), options);
  // Remove symbolic tie artifacts by contracting only connected equal-height
  // edges of the combined tree. Disconnected events at one HU stay distinct.
  DisjointSet sets(n);
  for (const auto &edge : edges)
    if (graph.compare(edge[0], edge[1]) == 0) sets.parent[sets.root(edge[0])] = sets.root(edge[1]);
  std::vector<Id> degree(n), offsets(n + 1);
  std::size_t roots = 0, retainedEdges = 0;
  for (Id i = 0; i < n; ++i) roots += sets.root(i) == i;
  for (auto &edge : edges) {
    edge[0] = sets.root(edge[0]); edge[1] = sets.root(edge[1]);
    if (edge[0] != edge[1]) { ++degree[edge[0]]; ++degree[edge[1]]; ++retainedEdges; }
  }
  if (retainedEdges + 1 != roots) throw std::logic_error("Plateau contraction did not preserve the tree");
  for (std::size_t i = 0; i < n; ++i) {
    if (std::size_t(offsets[i]) + degree[i] >= absent)
      throw std::length_error("Trilinear tree adjacency IDs exhausted");
    offsets[i + 1] = offsets[i] + degree[i];
  }
  std::vector<Id> adjacent(offsets.back()), cursor = offsets;
  for (const auto &edge : edges) if (edge[0] != edge[1]) {
    adjacent[cursor[edge[0]]++] = edge[1];
    adjacent[cursor[edge[1]]++] = edge[0];
  }
  edges.clear(); edges.shrink_to_fit();
  cursor.clear(); cursor.shrink_to_fit();
  TrilinearContourTree result;
  result.nativeSource = &source;
  result.complex.dimensions = source.dimensions;
  std::vector<Id> kept(n, absent);
  std::vector<ContourRegion> regions(n);
  for (Id id : order) if (sets.root(id) == id) {
    bool regular = degree[id] == 2;
    if (regular) {
      const int a = graph.compare(adjacent[offsets[id]], id);
      const int b = graph.compare(adjacent[offsets[id] + 1], id);
      regular = a*b < 0;
    }
    if (!regular) {
      kept[id] = result.nodes.size();
      regions[id] = {ContourRegion::Kind::Node, kept[id]};
      // Node heights stay exact HU; rank is for combinatorial ordering only.
      result.nodes.push_back({graph.value(id), result.nodes.size(), id});
    }
  }
  for (Id id = 0; id < n; ++id) if (kept[id] != absent)
    for (Id j = offsets[id]; j < offsets[id + 1]; ++j) {
      Id previous = id, next = adjacent[j];
      std::vector<Id> interior;
      while (kept[next] == absent) {
        interior.push_back(next);
        const Id a = adjacent[offsets[next]], b = adjacent[offsets[next] + 1];
        const Id following = a == previous ? b : a;
        previous = next; next = following;
      }
      if (id > next) continue;
      const ContourRegion region{ContourRegion::Kind::Arc, unsigned(result.arcs.size())};
      for (Id node : interior) regions[node] = region;
      unsigned a = kept[id], b = kept[next];
      if (graph.compare(id, next) > 0) std::swap(a, b);
      result.arcs.push_back({a, b});
    }
  if (result.arcs.size() + 1 != result.nodes.size())
    throw std::logic_error("Reduced implicit trilinear quotient is not a tree");
  result.vertexRegions.resize(source.density.size());
  for (Id id = 0; id < source.density.size(); ++id) {
    if (!(id % 4096)) options.checkpoint(TrilinearBuildStage::Ownership, id, source.density.size());
    result.vertexRegions[id] = regions[sets.root(id)];
    if (result.vertexRegions[id].kind == ContourRegion::Kind::Outside)
      throw std::logic_error("Native CT vertex lost its contour owner");
  }
  for (const auto &node : result.nodes) result.complex.heights.push_back(node.value);
  auto &heights = result.complex.heights;
  heights.erase(std::unique(heights.begin(), heights.end(), [](const auto &a, const auto &b) {
    return compareTrilinearCriticalValues(a, b) == 0;
  }), heights.end());
  result.complex.cuts.push_back(heights.front().a);
  for (unsigned i = 1; i < heights.size(); ++i)
    result.complex.cuts.push_back(trilinearBetweenValues(heights[i - 1], heights[i]));
  result.complex.cuts.push_back(heights.back().a);
  const auto critical = result.nodes.size();
  std::vector<Id> heads(critical, absent);
  struct Link { Id neighbor, arc, next; };
  std::vector<Link> links;
  links.reserve(2*result.arcs.size());
  for (Id arc = 0; arc < result.arcs.size(); ++arc) {
    const auto &edge = result.arcs[arc];
    links.push_back({edge.to, arc, heads[edge.from]}); heads[edge.from] = links.size() - 1;
    links.push_back({edge.from, arc, heads[edge.to]}); heads[edge.to] = links.size() - 1;
  }
  result.lookupParent.assign(critical, absent);
  result.lookupParentArc.assign(critical, absent);
  result.lookupDepth.resize(critical);
  result.lookupParent[0] = 0;
  std::vector<Id> pending{0};
  while (!pending.empty()) {
    const auto node = pending.back(); pending.pop_back();
    for (Id link = heads[node]; link != absent; link = links[link].next) {
      const auto &next = links[link];
      if (result.lookupParent[next.neighbor] != absent) continue;
      result.lookupParent[next.neighbor] = node;
      result.lookupParentArc[next.neighbor] = next.arc;
      result.lookupDepth[next.neighbor] = result.lookupDepth[node] + 1;
      pending.push_back(next.neighbor);
    }
  }
  options.checkpoint(TrilinearBuildStage::Ownership, source.density.size(), source.density.size());
  return result;
}
} // namespace topology
