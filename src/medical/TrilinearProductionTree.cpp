#include "topology/medical/TrilinearContourTree.hpp"
#include "TrilinearGraphOrder.hpp"
#include "TrilinearImplicitGraph.hpp"
#include "TrilinearLookup.hpp"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <future>
#include <numeric>
#include <string>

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
template <class Checkpoint>
CompactTree sweep(const detail::TrilinearImplicitGraph &graph, const std::vector<Id> &order,
    bool reverse, const Checkpoint &checkpoint) {
  const auto n = graph.size();
  CompactTree result(n);
  DisjointSet sets(n);
  std::vector<bool> active(n);
  for (std::size_t i = 0; i < n; ++i) {
    if (!(i % 4096)) checkpoint(i);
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
  checkpoint(n);
  return result;
}
// The join and split sweeps only read the immutable graph and order, so the
// split sweep runs on a worker. Callbacks stay on the calling thread: the
// worker publishes progress and stops at the next poll after cancellation.
std::pair<CompactTree, CompactTree> sweeps(const detail::TrilinearImplicitGraph &graph,
    const std::vector<Id> &order, const TrilinearBuildOptions &options) {
  const auto n = order.size();
  std::atomic<bool> stop{false};
  std::atomic<std::size_t> splitDone{0};
  struct Stopped {};
  auto worker = std::async(std::launch::async, [&] {
    return sweep(graph, order, true, [&](std::size_t i) {
      splitDone = i;
      if (stop) throw Stopped{};
    });
  });
  try {
    auto join = sweep(graph, order, false, [&](std::size_t i) {
      options.checkpoint(TrilinearBuildStage::Join, i, n);
    });
    while (worker.wait_for(std::chrono::milliseconds(50)) != std::future_status::ready)
      options.checkpoint(TrilinearBuildStage::Split, splitDone, n);
    options.checkpoint(TrilinearBuildStage::Split, n, n);
    return {std::move(join), worker.get()};
  } catch (...) {
    stop = true;
    worker.wait(); // The worker borrows this frame; never leave it running.
    throw;
  }
}
std::vector<std::array<Id, 2>> combine(CompactTree join, CompactTree split,
    const TrilinearBuildOptions &options) {
  const auto n = join.parent.size();
  std::vector<bool> alive(n, true), queued(n);
  // A stack avoids a queue whose stale duplicate entries grow with edge count.
  std::vector<Id> pending;
  pending.reserve(n); // At most one queued entry per live node; no growth transient.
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
  if (source.density.size() > std::min(options.maxSweepBytes, options.maxWorkingBytes)/48)
    throw std::length_error("Native CT exceeds the trilinear working-container budget");
  auto graph = detail::trilinearImplicitGraph(source, options);
  const auto n = graph.size();
  // Conservative container allowance for sweeps, combination and reduction.
  // Exact event arithmetic and the borrowed CT are accounted separately from it.
  const auto graphBytes = graph.allocatedBytes();
  if (n > options.maxSweepBytes/48 || graphBytes > options.maxWorkingBytes ||
      n > (options.maxWorkingBytes - graphBytes)/48)
    throw std::length_error("Trilinear sweep container budget exceeded: " + std::to_string(n) +
        " graph nodes, " + std::to_string(graphBytes + 48*n) + " projected live bytes");
  auto sorted = detail::trilinearGraphOrder(graph, options);
  const auto &order = sorted.order;
  const auto &rank = sorted.rank;
  // Exact height order of two graph nodes, from the precomputed exact ranks.
  const auto compare = [&](Id a, Id b) { return rank[a] < rank[b] ? -1 : rank[a] > rank[b] ? 1 : 0; };
  auto [join, split] = sweeps(graph, order, options);
  auto edges = combine(std::move(join), std::move(split), options);
  // Remove symbolic tie artifacts by contracting only connected equal-height
  // edges of the combined tree. Disconnected events at one HU stay distinct.
  DisjointSet sets(n);
  for (const auto &edge : edges)
    if (compare(edge[0], edge[1]) == 0) sets.parent[sets.root(edge[0])] = sets.root(edge[1]);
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
  std::size_t criticalCount = 0;
  for (Id id : order) if (sets.root(id) == id) {
    bool regular = degree[id] == 2;
    if (regular) {
      const int a = compare(adjacent[offsets[id]], id);
      const int b = compare(adjacent[offsets[id] + 1], id);
      regular = a*b < 0;
    }
    if (!regular) {
      kept[id] = 0;
      ++criticalCount;
    }
  }
  const std::size_t base = (order.capacity() + rank.capacity() + sets.parent.capacity() + degree.capacity() +
      offsets.capacity() + adjacent.capacity() + kept.capacity())*sizeof(Id) +
      regions.capacity()*sizeof(ContourRegion) + source.density.size()*sizeof(ContourRegion);
  const std::size_t criticalBytes = sizeof(TrilinearContourComplex::Node) +
      sizeof(TrilinearContourTree::Arc) + 16*sizeof(Id);
  const std::size_t required = base + criticalBytes*criticalCount + 2*sizeof(TrilinearRational);
  if (required > options.maxSweepBytes || required > options.maxWorkingBytes - graphBytes)
    throw std::length_error("Reduced trilinear tree exceeds the working-container budget: " +
        std::to_string(criticalCount) + " critical nodes, " + std::to_string(required + graphBytes) + " projected live bytes");
  if (!criticalCount) throw std::logic_error("Trilinear quotient has no critical node");
  result.nodes.reserve(criticalCount);
  result.arcs.reserve(criticalCount - 1);
  for (Id id : order) if (kept[id] != absent) {
    kept[id] = result.nodes.size();
    regions[id] = {ContourRegion::Kind::Node, kept[id]};
    result.nodes.push_back({graph.value(id), result.nodes.size(), id});
  }
  for (Id id = 0; id < n; ++id) if (kept[id] != absent)
    for (Id j = offsets[id]; j < offsets[id + 1]; ++j) {
      Id previous = id, next = adjacent[j];
      while (kept[next] == absent) {
        const Id a = adjacent[offsets[next]], b = adjacent[offsets[next] + 1];
        const Id following = a == previous ? b : a;
        previous = next; next = following;
      }
      if (id > next) continue;
      const ContourRegion region{ContourRegion::Kind::Arc, unsigned(result.arcs.size())};
      // A second linear walk assigns regular owners without a potentially
      // multi-gigabyte temporary vector for a long monotone contour chain.
      Id ownerPrevious = id, owner = adjacent[j];
      while (kept[owner] == absent) {
        regions[owner] = region;
        const Id a = adjacent[offsets[owner]], b = adjacent[offsets[owner] + 1];
        const Id following = a == ownerPrevious ? b : a;
        ownerPrevious = owner; owner = following;
      }
      unsigned a = kept[id], b = kept[next];
      if (compare(id, next) > 0) std::swap(a, b);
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
  // Production nodes already retain the exact sorted critical heights. Keep
  // only box extrema for measure bounds, not duplicate height/separator arrays.
  for (unsigned node : {0u, unsigned(result.nodes.size() - 1)})
    if (result.nodes[node].value.b != 0 && result.nodes[node].value.d != 0)
      throw std::logic_error("Full-box extrema must be native rational values");
  result.complex.cuts = {result.nodes.front().value.a, result.nodes.back().value.a};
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
  detail::trilinearLookupJumps(result);
  options.checkpoint(TrilinearBuildStage::Ownership, source.density.size(), source.density.size());
  return result;
}
} // namespace topology
