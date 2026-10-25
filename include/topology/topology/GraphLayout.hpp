#pragma once
#include "topology/topology/Graph.hpp"

namespace topology {
// Full-graph layout: filtering must reuse coordinates rather than recompute
// them.
std::vector<glm::vec2> graphLayout2D(const Graph &graph,
                                     bool descending = false);

struct GraphView2D {
  glm::vec2 offset{}; // Fractions of the unzoomed view extent.
  float zoom = 1;
  glm::vec4 bounds(float minimum,
                   float maximum) const; // left, right, bottom, top
  glm::vec2 position(glm::vec2 pixel, glm::vec2 size, float minimum,
                     float maximum) const;
  void pan(glm::vec2 pixels, glm::vec2 size);
  void zoomAt(float factor, glm::vec2 pixel, glm::vec2 size);
  void focus(glm::vec2 point, float minimum, float maximum);
};

// Display coordinates only: y preserves normalized scalar value, x/z separate
// branches.
std::vector<glm::vec3> graphLayout3D(const Graph &graph, float minimum,
                                     float maximum);
// Pixels use top-left origin. Depth decides between overlapping node hit
// targets.
int pickGraphNode(const std::vector<glm::vec3> &positions,
                  const glm::mat4 &matrix, glm::vec2 size, glm::vec2 pixel,
                  float radius = 10.f);
} // namespace topology
