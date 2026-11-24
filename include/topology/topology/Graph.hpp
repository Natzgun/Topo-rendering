#pragma once
#include "topology/geometry/Surface.hpp"
#include <string>

namespace topology {

struct GraphNode {
  static constexpr int superarcRegionInterval = -2;
  glm::vec2 position{}; // x is a layout coordinate; y is scalar height.
  std::string label;
  int interval = -1;
  float lower = 0, upper = 0;
  std::vector<unsigned> members; // Vertex IDs; empty for analytic Reeb nodes.
};

struct GraphEdge {
  unsigned from = 0, to = 0;
  std::vector<glm::vec2> path;
};

struct Graph {
  std::vector<GraphNode> nodes;
  std::vector<GraphEdge> edges;
  unsigned componentCount() const;
  int cycleRank() const; // E - V + C; parallel edges are significant.
};

// Reference models for these explicit surfaces and f(x,y,z)=y, not a mesh Reeb
// solver. Critical heights of the procedural branched torus are approximations.
Graph analyticReebGraph(Shape shape);
std::vector<float> criticalHeights(Shape shape);

} // namespace topology
