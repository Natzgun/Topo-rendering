#include "topology/medical/VolumeTopology.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>

namespace topology {
namespace {
void validate(const OrganVolume &v) {
  if (!v.count || v.scalar.size() != v.mask.size() ||
      !std::isfinite(v.minimum) || !std::isfinite(v.maximum))
    throw std::invalid_argument(
        "Topology needs a nonempty finite scalar field");
}
void layout(Graph &graph, const OrganVolume &volume) {
  for (auto &node : graph.nodes) {
    double sum = 0;
    for (unsigned id : node.members)
      sum += volume.coordinates(id).x;
    node.position.x = node.members.empty()
                          ? 0.f
                          : static_cast<float>(
                                sum / node.members.size() /
                                    std::max(1, volume.dimensions.x - 1) * 1.8 -
                                0.9);
  }
  for (auto &edge : graph.edges) {
    if (graph.nodes[edge.from].position.y > graph.nodes[edge.to].position.y)
      std::swap(edge.from, edge.to);
    edge.path = {graph.nodes[edge.from].position,
                 graph.nodes[edge.to].position};
  }
}
Graph bands(const OrganVolume &v, int intervals, float overlap, bool mapper) {
  validate(v);
  if (intervals < 2 || intervals > 64 || !std::isfinite(overlap) ||
      overlap < 0 || overlap >= 0.5f)
    throw std::invalid_argument("Expected 2..64 bands and overlap in [0, 0.5)");
  Graph graph;
  std::vector<int> previous(v.mask.size(), -1), owner(v.mask.size(), -1);
  std::vector<uint8_t> available(v.mask.size());
  std::set<std::pair<unsigned, unsigned>> edges;
  const float range = v.maximum - v.minimum;
  if (range == 0)
    intervals = 1;
  const float width = range / (intervals - (intervals - 1) * overlap);
  for (int band = 0; band < intervals; ++band) {
    const float low = v.minimum + band * width * (1 - overlap);
    const float high = band == intervals - 1 ? v.maximum : low + width;
    for (unsigned i = 0; i < v.mask.size(); ++i) {
      if (!v.mask[i]) {
        available[i] = 0;
        continue;
      }
      if (mapper)
        available[i] = v.mask[i] && v.scalar[i] >= low && v.scalar[i] <= high;
      else {
        const int bin =
            range == 0 ? 0
                       : std::clamp(static_cast<int>((v.scalar[i] - v.minimum) /
                                                     range * intervals),
                                    0, intervals - 1);
        available[i] = v.mask[i] && bin == band;
      }
    }
    for (unsigned seed = 0; seed < v.mask.size(); ++seed) {
      if (!available[seed])
        continue;
      GraphNode node;
      node.interval = band;
      node.lower = low;
      node.upper = high;
      node.label = mapper ? "Cover component" : "Band component";
      const unsigned id = static_cast<unsigned>(graph.nodes.size());
      node.members.push_back(seed);
      available[seed] = 0;
      double sum = 0;
      for (size_t head = 0; head < node.members.size(); ++head) {
        const unsigned voxel = node.members[head];
        sum += v.scalar[voxel];
        if (mapper && previous[voxel] >= 0)
          edges.emplace(previous[voxel], id);
        previous[voxel] = static_cast<int>(id);
        owner[voxel] = static_cast<int>(id);
        v.neighbors(voxel, [&](unsigned n) {
          if (available[n]) {
            available[n] = 0;
            node.members.push_back(n);
          }
        });
      }
      node.position.y = static_cast<float>(sum / node.members.size());
      graph.nodes.push_back(std::move(node));
    }
  }
  if (!mapper) {
    for (unsigned i = 0; i < v.mask.size(); ++i)
      if (v.mask[i]) {
        if (owner[i] < 0)
          throw std::runtime_error("Band partition missed a voxel");
        v.neighbors(i, [&](unsigned n) {
          if (owner[n] != owner[i])
            edges.emplace(std::min(owner[i], owner[n]),
                          std::max(owner[i], owner[n]));
        });
      }
  }
  for (auto [a, b] : edges)
    graph.edges.push_back({a, b, {}});
  layout(graph, v);
  return graph;
}
} // namespace

Graph volumeMapper(const OrganVolume &v, int intervals, float overlap) {
  if (overlap <= 0)
    throw std::invalid_argument("Mapper overlap must be positive");
  return bands(v, intervals, overlap, true);
}
Graph volumeBandGraph(const OrganVolume &v, int intervals) {
  return bands(v, intervals, 0, false);
}

Graph volumeMergeTree(const OrganVolume &v, bool descending) {
  validate(v);
  std::vector<unsigned> order;
  order.reserve(v.count);
  for (unsigned i = 0; i < v.mask.size(); ++i)
    if (v.mask[i])
      order.push_back(i);
  std::sort(order.begin(), order.end(), [&](unsigned a, unsigned b) {
    if (v.scalar[a] == v.scalar[b])
      return a < b;
    return descending ? v.scalar[a] > v.scalar[b] : v.scalar[a] < v.scalar[b];
  });
  std::vector<int> parent(v.mask.size(), -1), top(v.mask.size(), -1);
  std::vector<unsigned> size(v.mask.size(), 1);
  const auto root = [&](unsigned id) {
    unsigned r = id;
    while (parent[r] != static_cast<int>(r))
      r = parent[r];
    while (id != r) {
      const unsigned next = parent[id];
      parent[id] = r;
      id = next;
    }
    return r;
  };
  const auto unite = [&](unsigned a, unsigned b) {
    a = root(a);
    b = root(b);
    if (a == b)
      return;
    if (size[a] < size[b])
      std::swap(a, b);
    parent[b] = a;
    size[a] += size[b];
  };
  Graph graph;
  for (size_t begin = 0; begin < order.size();) {
    size_t end = begin + 1;
    const float value = v.scalar[order[begin]];
    while (end < order.size() && v.scalar[order[end]] == value)
      ++end;
    // Capture the old component tops before this whole plateau is activated.
    std::vector<std::pair<unsigned, unsigned>> old;
    for (size_t k = begin; k < end; ++k)
      v.neighbors(order[k], [&](unsigned n) {
        if (parent[n] >= 0)
          old.emplace_back(order[k], static_cast<unsigned>(top[root(n)]));
      });
    for (size_t k = begin; k < end; ++k)
      parent[order[k]] = order[k];
    for (size_t k = begin; k < end; ++k)
      v.neighbors(order[k], [&](unsigned n) {
        if (parent[n] >= 0)
          unite(order[k], n);
      });
    std::map<unsigned, std::set<unsigned>> children;
    for (auto [id, node] : old)
      children[root(id)].insert(node);
    for (size_t k = begin; k < end; ++k)
      children[root(order[k])];
    for (const auto &[r, incoming] : children) {
      if (incoming.size() == 1)
        top[r] = *incoming.begin();
      else {
        GraphNode node;
        node.position.y = node.lower = node.upper = value;
        node.label =
            incoming.empty() ? (descending ? "Maximum" : "Minimum") : "Merge";
        top[r] = static_cast<int>(graph.nodes.size());
        graph.nodes.push_back(std::move(node));
        for (unsigned child : incoming)
          graph.edges.push_back({child, static_cast<unsigned>(top[r]), {}});
      }
    }
    for (size_t k = begin; k < end; ++k) {
      auto &node = graph.nodes[top[root(order[k])]];
      node.members.push_back(order[k]);
      node.lower = std::min(node.lower, value);
      node.upper = std::max(node.upper, value);
    }
    begin = end;
  }
  // End each final branch at its component's last filtration value.
  std::set<unsigned> roots;
  for (unsigned id : order)
    roots.insert(root(id));
  for (unsigned r : roots) {
    const unsigned from = top[r];
    auto &branch = graph.nodes[from];
    const float value = descending ? branch.lower : branch.upper;
    if (value == branch.position.y)
      continue;
    GraphNode end;
    end.position.y = end.lower = end.upper = value;
    end.label = "Root";
    // Terminal nodes select their extremal plateau; branch nodes select their
    // arc region.
    for (unsigned id : branch.members)
      if (v.scalar[id] == value)
        end.members.push_back(id);
    const unsigned to = static_cast<unsigned>(graph.nodes.size());
    graph.nodes.push_back(std::move(end));
    graph.edges.push_back({from, to, {}});
  }
  layout(graph, v);
  return graph;
}
} // namespace topology
