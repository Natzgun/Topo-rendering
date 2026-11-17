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

} // namespace topology
