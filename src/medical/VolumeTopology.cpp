#include "topology/medical/VolumeTopology.hpp"
#include <algorithm>
#include <cmath>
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
} // namespace

Graph volumeMapper(const OrganVolume &v, int intervals, float overlap) {
  validate(v);
  if (intervals < 2 || intervals > 64 || !std::isfinite(overlap) ||
      overlap <= 0 || overlap >= 0.5f)
    throw std::invalid_argument("Expected 2..64 bands and overlap in (0, 0.5)");
  Graph graph;
  std::vector<int> previous(v.mask.size(), -1);
  std::vector<uint8_t> available(v.mask.size());
  std::set<std::pair<unsigned, unsigned>> edges;
  const float range = v.maximum - v.minimum;
  if (range == 0)
    intervals = 1;
  const float width = range / (intervals - (intervals - 1) * overlap);
  for (int band = 0; band < intervals; ++band) {
    const float low = v.minimum + band * width * (1 - overlap);
    const float high = band == intervals - 1 ? v.maximum : low + width;
    for (unsigned i = 0; i < v.mask.size(); ++i)
      available[i] = v.mask[i] && v.scalar[i] >= low && v.scalar[i] <= high;
    for (unsigned seed = 0; seed < v.mask.size(); ++seed) {
      if (!available[seed])
        continue;
      GraphNode node;
      node.interval = band;
      node.lower = low;
      node.upper = high;
      node.label = "Cover component";
      const unsigned id = static_cast<unsigned>(graph.nodes.size());
      node.members.push_back(seed);
      available[seed] = 0;
      double sum = 0;
      for (size_t head = 0; head < node.members.size(); ++head) {
        const unsigned voxel = node.members[head];
        sum += v.scalar[voxel];
        if (previous[voxel] >= 0)
          edges.emplace(previous[voxel], id);
        previous[voxel] = static_cast<int>(id);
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
  for (auto [a, b] : edges)
    graph.edges.push_back({a, b, {}});
  layout(graph, v);
  return graph;
}
} // namespace topology
