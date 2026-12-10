#include "topology/medical/ContourBranches.hpp"
#include <algorithm>
#include <cmath>
#include <queue>
#include <stdexcept>
#include <tuple>
#include <limits>

namespace topology {
namespace {
// Incident edges of every node as intrusive doubly-linked lists: O(1) attach
// and detach without a heap node per entry. Slot 2e is edge e at its first
// endpoint, 2e+1 at its second. Only degrees up to two are ever enumerated.
struct Incidence {
  static constexpr unsigned none = std::numeric_limits<unsigned>::max();
  std::vector<unsigned> head, degree, next, previous;
  explicit Incidence(std::size_t nodes) : head(nodes, none), degree(nodes) {}
  void add(unsigned node, unsigned slot) {
    if (slot >= next.size()) { next.resize(slot + 1, none); previous.resize(slot + 1, none); }
    next[slot] = head[node]; previous[slot] = none;
    if (head[node] != none) previous[head[node]] = slot;
    head[node] = slot; ++degree[node];
  }
  void remove(unsigned node, unsigned slot) {
    if (previous[slot] != none) next[previous[slot]] = next[slot];
    else head[node] = next[slot];
    if (next[slot] != none) previous[next[slot]] = previous[slot];
    --degree[node];
  }
  std::size_t size(unsigned node) const { return degree[node]; }
  unsigned only(unsigned node) const { return head[node]/2; }
  // The two incident edges in increasing ID order.
  std::pair<unsigned, unsigned> pair(unsigned node) const {
    const unsigned a = head[node]/2, b = next[head[node]]/2;
    return {std::min(a, b), std::max(a, b)};
  }
};
} // namespace
ContourBranches::ContourBranches(const Graph &g)
    : ContourBranches(g, [&](unsigned a, unsigned b) {
        return std::abs(g.nodes[a].position.y - g.nodes[b].position.y);
      }) {}
ContourBranches::ContourBranches(const Graph &g,
    const std::function<long double(unsigned, unsigned)> &persistenceBetween)
    : ContourBranches(g, persistenceBetween, [&](unsigned a, unsigned b) {
        return g.nodes[a].position.y < g.nodes[b].position.y;
      }) {}
ContourBranches::ContourBranches(const Graph &g,
    const std::function<long double(unsigned, unsigned)> &persistenceBetween,
    const std::function<bool(unsigned, unsigned)> &less,
    const std::function<void()> &checkpoint,
    const std::vector<ContourPruningCost> &costs)
    : arcBranch(g.edges.size(), std::numeric_limits<unsigned>::max()),
      nodeBranch(g.nodes.size(), std::numeric_limits<unsigned>::max()) {
  if (checkpoint) checkpoint();
  if (g.cycleRank() != 0)
    throw std::invalid_argument("Branch decomposition requires a forest");
  if (!costs.empty() && costs.size() != g.edges.size())
    throw std::invalid_argument("Directional pruning costs must match contour arcs");
  for (const auto &cost : costs)
    if (!std::isfinite(cost.towardFrom) || !std::isfinite(cost.towardTo) ||
        cost.towardFrom < 0 || cost.towardTo < 0)
      throw std::invalid_argument("Pruning costs must be finite and nonnegative");
  struct Edge {
    unsigned a, b;
    std::vector<unsigned> arcs, nodes, children;
    ContourPruningCost cost;
  };
  std::vector<Edge> edges;
  Incidence adjacent(g.nodes.size());
  std::vector<std::vector<unsigned>> waiting(g.nodes.size());
  std::vector<unsigned> below(g.nodes.size()), above(g.nodes.size());
  const auto other = [&](unsigned e, unsigned n) {
    return edges[e].a == n ? edges[e].b : edges[e].a;
  };
  const auto attach = [&](Edge edge) {
    const unsigned a = edge.a, b = edge.b;
    const bool ascending = less(a, b), descending = less(b, a);
    below[a] += descending; above[a] += ascending;
    below[b] += ascending; above[b] += descending;
    adjacent.add(a, 2*unsigned(edges.size()));
    adjacent.add(b, 2*unsigned(edges.size()) + 1);
    edges.push_back(std::move(edge));
  };
  const auto detach = [&](unsigned id) {
    const auto &edge = edges[id];
    const unsigned a = edge.a, b = edge.b;
    const bool ascending = less(a, b), descending = less(b, a);
    below[a] -= descending; above[a] -= ascending;
    below[b] -= ascending; above[b] -= descending;
    adjacent.remove(a, 2*id);
    adjacent.remove(b, 2*id + 1);
  };
  for (unsigned i = 0; i < g.edges.size(); ++i) {
    if (!(i % 4096) && checkpoint) checkpoint();
    const auto &e = g.edges[i];
    attach({e.from, e.to, {i}, {}, {}, costs.empty() ? ContourPruningCost{} : costs[i]});
  }
  using Candidate = std::tuple<long double, unsigned, unsigned>;
  std::priority_queue<Candidate, std::vector<Candidate>,
                      std::greater<Candidate>>
      queue;
  const auto enqueue = [&](unsigned n) {
    if (adjacent.size(n) == 1) {
      const unsigned e = adjacent.only(n);
      const long double persistence = costs.empty() ? persistenceBetween(n, other(e, n))
          : edges[e].a == n ? edges[e].cost.towardTo : edges[e].cost.towardFrom;
      if (!std::isfinite(persistence) || persistence < 0)
        throw std::invalid_argument("Branch persistence must be finite and nonnegative");
      queue.emplace(persistence, n, e);
    }
  };
  const auto collapse = [&](unsigned saddle) {
    if (adjacent.size(saddle) != 2)
      return;
    const auto [x, y] = adjacent.pair(saddle);
    const unsigned a = other(x, saddle), b = other(y, saddle);
    if (!((less(a, saddle) && less(saddle, b)) || (less(b, saddle) && less(saddle, a))))
      return;
    Edge joined{a, b, {}, {saddle}, std::move(waiting[saddle]), {}};
    joined.cost.towardFrom = edges[x].a == a ? edges[x].cost.towardFrom : edges[x].cost.towardTo;
    joined.cost.towardTo = edges[y].a == b ? edges[y].cost.towardFrom : edges[y].cost.towardTo;
    const auto merge = [](auto &target, auto &source) {
      if (target.size() < source.size())
        target.swap(source);
      target.insert(target.end(), source.begin(), source.end());
      std::vector<unsigned>().swap(source);
    };
    for (unsigned e : {x, y}) {
      merge(joined.arcs, edges[e].arcs);
      merge(joined.nodes, edges[e].nodes);
      merge(joined.children, edges[e].children);
    }
    detach(x);
    detach(y);
    attach(std::move(joined));
    enqueue(a);
    enqueue(b);
  };
  for (unsigned n = 0; n < g.nodes.size(); ++n) {
    if (!adjacent.size(n)) {
      nodeBranch[n] = branches.size();
      branches.push_back({-1, 0, n, n, 0, {}});
    }
    enqueue(n);
  }
  for (unsigned n = 0; n < g.nodes.size(); ++n)
    collapse(n);
  std::size_t steps = 0;
  while (!queue.empty()) {
    if (!(steps++ % 4096) && checkpoint) checkpoint();
    const auto [priority, leaf, id] = queue.top();
    queue.pop();
    if (adjacent.size(leaf) != 1 || adjacent.only(leaf) != id)
      continue;
    auto &edge = edges[id];
    const unsigned saddle = other(id, leaf), branch = branches.size();
    const bool root = adjacent.size(saddle) == 1;
    // A cancellation must leave a monotone continuation through the saddle.
    // In particular, never prune the unique descending arm of a split saddle.
    if (!root && below[saddle] && above[saddle] &&
        ((less(leaf, saddle) && below[saddle] == 1) ||
         (less(saddle, leaf) && above[saddle] == 1)))
      continue;
    branches.push_back({-1, 0, leaf, saddle,
        static_cast<float>(persistenceBetween(leaf, saddle)), std::move(edge.arcs), priority});
    nodeBranch[leaf] = branch;
    for (unsigned n : edge.nodes)
      nodeBranch[n] = branch;
    for (unsigned arc : branches.back().arcs)
      arcBranch[arc] = branch;
    for (unsigned child : edge.children)
      branches[child].parent = branch;
    for (unsigned child : waiting[leaf])
      branches[child].parent = branch;
    if (root) {
      nodeBranch[saddle] = branch;
      for (unsigned child : waiting[saddle])
        branches[child].parent = branch;
    } else {
      waiting[saddle].push_back(branch);
    }
    detach(id);
    collapse(saddle);
    enqueue(saddle);
  }
  if (std::find(arcBranch.begin(), arcBranch.end(),
                std::numeric_limits<unsigned>::max()) != arcBranch.end() ||
      std::find(nodeBranch.begin(), nodeBranch.end(),
                std::numeric_limits<unsigned>::max()) != nodeBranch.end())
    throw std::logic_error(
        "Branch decomposition left unassigned contour regions");
  // Parents are created after children. No recursion, even for noisy CT trees.
  for (size_t i = branches.size(); i-- > 0;) {
    auto &b = branches[i];
    if (b.parent >= 0)
      b.depth = branches[b.parent].depth + 1;
  }
}
unsigned ContourBranches::owner(ContourRegion region) const {
  if (region.kind == ContourRegion::Kind::Outside)
    throw std::invalid_argument("Outside has no branch");
  return region.kind == ContourRegion::Kind::Node ? nodeBranch.at(region.index)
                                                  : arcBranch.at(region.index);
}
std::vector<unsigned> ContourBranches::representatives(float threshold) const {
  std::vector<unsigned> result(branches.size());
  for (size_t i = branches.size(); i-- > 0;) {
    const auto &b = branches[i];
    result[i] =
        b.parent >= 0 && (b.persistence < threshold ||
                          result[b.parent] != static_cast<unsigned>(b.parent))
            ? result[b.parent]
            : static_cast<unsigned>(i);
  }
  return result;
}
Graph ContourBranches::display(const Graph &g,
                               const std::vector<unsigned> &representative,
                               std::vector<unsigned> &nodeIds,
                               std::vector<unsigned> &edgeBranches) const {
  Graph result;
  nodeIds.clear();
  edgeBranches.clear();
  std::vector<std::vector<unsigned>> points(branches.size());
  for (unsigned i = 0; i < branches.size(); ++i) {
    if (representative.at(i) != i)
      continue;
    const auto &b = branches[i];
    points[i].push_back(b.extremum);
    points[i].push_back(b.saddle);
    if (b.parent >= 0)
      points[b.parent].push_back(b.saddle);
  }
  std::vector<int> ids(g.nodes.size(), -1);
  const auto node = [&](unsigned n) {
    if (ids[n] < 0) {
      ids[n] = result.nodes.size();
      result.nodes.push_back(g.nodes[n]);
      nodeIds.push_back(n);
    }
    return static_cast<unsigned>(ids[n]);
  };
  for (unsigned i = 0; i < branches.size(); ++i) {
    auto &path = points[i];
    std::sort(path.begin(), path.end(), [&](unsigned a, unsigned b) {
      return std::make_pair(g.nodes[a].position.y, a) <
             std::make_pair(g.nodes[b].position.y, b);
    });
    path.erase(std::unique(path.begin(), path.end()), path.end());
    for (unsigned n : path)
      node(n);
    for (size_t j = 1; j < path.size(); ++j) {
      result.edges.push_back({node(path[j - 1]), node(path[j]), {}});
      edgeBranches.push_back(i);
    }
  }
  return result;
}
} // namespace topology
