#include "topology/topology/Graph.hpp"
#include <cmath>
#include <queue>

namespace topology {

unsigned Graph::componentCount() const {
  std::vector<std::vector<unsigned>> neighbors(nodes.size());
  for (const auto &edge : edges) {
    neighbors.at(edge.from).push_back(edge.to);
    neighbors.at(edge.to).push_back(edge.from);
  }
  std::vector<bool> seen(nodes.size(), false);
  unsigned count = 0;
  for (unsigned start = 0; start < nodes.size(); ++start) {
    if (seen[start])
      continue;
    ++count;
    std::queue<unsigned> pending;
    pending.push(start);
    seen[start] = true;
    while (!pending.empty()) {
      const unsigned current = pending.front();
      pending.pop();
      for (unsigned next : neighbors[current]) {
        if (!seen[next]) {
          seen[next] = true;
          pending.push(next);
        }
      }
    }
  }
  return count;
}

int Graph::cycleRank() const {
  return static_cast<int>(edges.size()) - static_cast<int>(nodes.size()) +
         static_cast<int>(componentCount());
}

std::vector<float> criticalHeights(Shape shape) {
  const float R = TorusSurface::majorRadius, r = TorusSurface::minorRadius;
  if (shape == Shape::Sphere)
    return {-SphereSurface::radius, SphereSurface::radius};
  if (shape == Shape::TwinPeaks) {
    const float peak = TwinPeaksSurface::shear * SphereSurface::radius *
                           SphereSurface::radius +
                       1 / (4 * TwinPeaksSurface::shear);
    return {-SphereSurface::radius, SphereSurface::radius, peak, peak};
  }
  if (shape == Shape::HorizontalTorus)
    return {-r, r};
  if (shape == Shape::BranchedTorus)
    return {-R - r, -R + r, R - r, 1.56f, 1.79f, 1.94f, 2.06f, 2.184f};
  return {-R - r, -R + r, R - r, R + r};
}

Graph analyticReebGraph(Shape shape) {
  Graph graph;
  const auto heights = criticalHeights(shape);
  for (unsigned i = 0; i < heights.size(); ++i) {
    GraphNode node;
    node.position = {0, heights[i]};
    node.label = i == 0
                     ? "Minimum"
                     : (i + 1 == heights.size() ? "Maximum"
                                                : (i == 1 ? "Split" : "Merge"));
    graph.nodes.push_back(node);
  }
  const auto addEdge = [&](unsigned from, unsigned to, float bend) {
    GraphEdge edge;
    edge.from = from;
    edge.to = to;
    for (int i = 0; i <= 48; ++i) {
      const float t = i / 48.0f;
      edge.path.push_back({glm::mix(graph.nodes[from].position.x,
                                    graph.nodes[to].position.x, t) +
                               bend * std::sin(3.14159265f * t),
                           glm::mix(heights[from], heights[to], t)});
    }
    graph.edges.push_back(edge);
  };
  if (shape == Shape::Sphere) {
    addEdge(0, 1, 0);
  } else if (shape == Shape::TwinPeaks) {
    graph.nodes[1].label = "Split saddle";
    graph.nodes[2].label = "Left maximum";
    graph.nodes[2].position.x = -0.7f;
    graph.nodes[3].label = "Right maximum";
    graph.nodes[3].position.x = 0.7f;
    addEdge(0, 1, 0);
    addEdge(1, 2, 0);
    addEdge(1, 3, 0);
  } else if (shape == Shape::VerticalTorus) {
    addEdge(0, 1, 0);
    addEdge(1, 2, -0.72f);
    addEdge(1, 2, 0.72f);
    addEdge(2, 3, 0);
  } else if (shape == Shape::BranchedTorus) {
    graph.nodes[3].label = "Side branch";
    graph.nodes[4].label = "Upper split";
    graph.nodes[5].label = "Side peak";
    graph.nodes[6].label = "Upper peak";
    graph.nodes[7].label = "Highest peak";
    graph.nodes[4].position.x = -0.20f;
    graph.nodes[5].position.x = 0.78f;
    graph.nodes[6].position.x = -0.85f;
    graph.nodes[7].position.x = 0.10f;
    addEdge(0, 1, 0);
    addEdge(1, 2, -0.72f);
    addEdge(1, 2, 0.72f);
    addEdge(2, 3, 0);
    addEdge(3, 4, 0);
    addEdge(3, 5, 0.10f);
    addEdge(4, 6, 0);
    addEdge(4, 7, 0);
  } else {
    graph.nodes[0].label = "Minimum circle";
    graph.nodes[1].label = "Maximum circle";
    addEdge(0, 1, -0.72f);
    addEdge(0, 1, 0.72f);
  }
  return graph;
}
} // namespace topology
