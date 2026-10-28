#include "topology/medical/TrilinearContourTree.hpp"
#include <algorithm>
#include <numeric>
#include <queue>
#include <set>

namespace topology {
namespace {
struct SweepTree {
  std::vector<int> parent;
  std::vector<std::set<unsigned>> children;
  explicit SweepTree(std::size_t n) : parent(n, -1), children(n) {}
  void attach(unsigned child, unsigned p) { parent[child] = p; children[p].insert(child); }
  void detach(unsigned child) {
    if (parent[child] >= 0) children[parent[child]].erase(child);
    parent[child] = -1;
  }
  void erase(unsigned node) {
    const int p = parent[node];
    const int child = children[node].empty() ? -1 : int(*children[node].begin());
    if (child >= 0) detach(child);
    detach(node);
    if (p >= 0 && child >= 0) attach(child, p);
  }
};
SweepTree sweep(const TrilinearContourComplex &complex,
    const std::vector<std::vector<unsigned>> &adjacent, bool reverse) {
  const auto n = complex.nodes.size();
  SweepTree result(n);
  std::vector<unsigned> order(n), parent(n);
  std::iota(order.begin(), order.end(), 0);
  std::iota(parent.begin(), parent.end(), 0);
  std::sort(order.begin(), order.end(), [&](unsigned a, unsigned b) {
    return std::make_pair(complex.nodes[a].batch, a) < std::make_pair(complex.nodes[b].batch, b);
  });
  if (reverse) std::reverse(order.begin(), order.end());
  std::vector<bool> active(n);
  for (unsigned node : order) {
    active[node] = true;
    for (unsigned edge : adjacent[node]) {
      const auto &arc = complex.arcs[edge];
      unsigned neighbor = arc.from == node ? arc.to : arc.from;
      if (!active[neighbor]) continue;
      while (parent[neighbor] != neighbor) {
        parent[neighbor] = parent[parent[neighbor]]; neighbor = parent[neighbor];
      }
      if (neighbor != node) { result.attach(neighbor, node); parent[neighbor] = node; }
    }
  }
  return result;
}
std::set<std::pair<unsigned, unsigned>> combine(SweepTree join, SweepTree split) {
  std::queue<unsigned> pending;
  const auto n = join.parent.size();
  for (unsigned i = 0; i < n; ++i) pending.push(i);
  std::vector<bool> alive(n, true);
  std::set<std::pair<unsigned, unsigned>> arcs;
  unsigned removed = 0;
  while (!pending.empty()) {
    const unsigned u = pending.front(); pending.pop();
    if (!alive[u]) continue;
    SweepTree *primary = nullptr;
    if (join.children[u].empty() && join.parent[u] >= 0 && split.children[u].size() <= 1)
      primary = &join;
    else if (split.children[u].empty() && split.parent[u] >= 0 && join.children[u].size() <= 1)
      primary = &split;
    else if (join.parent[u] < 0 && split.parent[u] < 0 &&
             join.children[u].empty() && split.children[u].empty()) {
      alive[u] = false; ++removed; continue;
    }
    if (!primary) continue;
    const unsigned p = primary->parent[u];
    arcs.emplace(std::min(u, p), std::max(u, p));
    const std::array<int, 4> affected{join.parent[u], split.parent[u],
        join.children[u].empty() ? -1 : int(*join.children[u].begin()),
        split.children[u].empty() ? -1 : int(*split.children[u].begin())};
    join.erase(u); split.erase(u); alive[u] = false; ++removed;
    for (int v : affected) if (v >= 0) pending.push(v);
  }
  if (removed != n || arcs.size() + 1 != n)
    throw std::logic_error("Exact trilinear join/split combination failed");
  return arcs;
}
} // namespace
TrilinearContourTree trilinearContourTree(const TrilinearField &field,
    const TrilinearTreeLimits &limits) {
  TrilinearContourTree result;
  result.limits = limits;
  result.complex = trilinearContourComplex(field, limits);
  const auto &complex = result.complex;
  const auto n = complex.nodes.size();
  std::vector<std::vector<unsigned>> adjacent(n);
  std::set<std::pair<unsigned, unsigned>> expected;
  for (unsigned e = 0; e < complex.arcs.size(); ++e) {
    const auto &arc = complex.arcs[e];
    adjacent[arc.from].push_back(e); adjacent[arc.to].push_back(e);
    expected.emplace(std::min(arc.from, arc.to), std::max(arc.from, arc.to));
  }
  auto join = sweep(complex, adjacent, false), split = sweep(complex, adjacent, true);
  result.joinParent = join.parent; result.splitParent = split.parent;
  if (combine(std::move(join), std::move(split)) != expected)
    throw std::logic_error("Join/split tree disagrees with exact band incidence");
  const auto other = [&](unsigned edge, unsigned node) {
    const auto &arc = complex.arcs[edge]; return arc.from == node ? arc.to : arc.from;
  };
  std::vector<int> kept(n, -1);
  result.complexNodeRegions.resize(n);
  result.complexArcRegions.resize(complex.arcs.size());
  for (unsigned u = 0; u < n; ++u) {
    bool regular = false;
    if (adjacent[u].size() == 2) {
      const auto a = complex.nodes[other(adjacent[u][0], u)].batch;
      const auto b = complex.nodes[other(adjacent[u][1], u)].batch;
      const auto t = complex.nodes[u].batch;
      regular = std::min(a, b) < t && t < std::max(a, b);
    }
    if (!regular) {
      kept[u] = result.nodes.size();
      result.complexNodeRegions[u] = {ContourRegion::Kind::Node, unsigned(kept[u])};
      result.nodes.push_back(complex.nodes[u]);
    }
  }
  for (unsigned u = 0; u < n; ++u) if (kept[u] >= 0)
    for (unsigned start : adjacent[u]) {
      unsigned edge = start, current = other(edge, u);
      std::vector<unsigned> edges{edge}, interior;
      while (kept[current] < 0) {
        interior.push_back(current);
        edge = adjacent[current][0] == edge ? adjacent[current][1] : adjacent[current][0];
        current = other(edge, current); edges.push_back(edge);
      }
      if (u > current) continue;
      const ContourRegion region{ContourRegion::Kind::Arc, unsigned(result.arcs.size())};
      for (unsigned e : edges) result.complexArcRegions[e] = region;
      for (unsigned v : interior) result.complexNodeRegions[v] = region;
      unsigned a = kept[u], b = kept[current];
      if (result.nodes[a].batch > result.nodes[b].batch) std::swap(a, b);
      result.arcs.push_back({a, b});
    }
  for (unsigned node : complex.vertexNodes)
    result.vertexRegions.push_back(result.complexNodeRegions[node]);
  return result;
}
} // namespace topology
