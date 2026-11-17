#include "topology/topology/GraphLayout.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <limits>
#include <numeric>

namespace topology {
std::vector<glm::vec2> graphLayout2D(const Graph &graph, bool descending) {
  const unsigned n = static_cast<unsigned>(graph.nodes.size());
  std::vector<glm::vec2> positions(n);
  std::vector<std::vector<unsigned>> adjacent(n);
  for (const auto &edge : graph.edges) {
    adjacent.at(edge.from).push_back(edge.to);
    adjacent.at(edge.to).push_back(edge.from);
  }
  std::vector<unsigned> roots(n);
  std::iota(roots.begin(), roots.end(), 0);
  std::stable_sort(roots.begin(), roots.end(), [&](unsigned a, unsigned b) {
    const float x = graph.nodes[a].position.y, y = graph.nodes[b].position.y;
    return descending ? x > y : x < y;
  });
  std::vector<int> parent(n, -1);
  std::vector<uint8_t> seen(n, 0);
  float lane = 0;
  for (unsigned root : roots)
    if (!seen[root]) {
      std::vector<unsigned> order, pending{root};
      seen[root] = 1;
      while (!pending.empty()) {
        const unsigned u = pending.back();
        pending.pop_back();
        order.push_back(u);
        for (unsigned v : adjacent[u])
          if (!seen[v]) {
            seen[v] = 1;
            parent[v] = static_cast<int>(u);
            pending.push_back(v);
          }
      }
      // Subtree leaf lanes separate branches; the spanning forest only lays out
      // cyclic graphs. Every original edge, including parallel edges, remains.
      for (auto i = order.rbegin(); i != order.rend(); ++i) {
        const unsigned u = *i;
        float left = std::numeric_limits<float>::infinity(), right = -left;
        for (unsigned v : adjacent[u])
          if (parent[v] == static_cast<int>(u)) {
            left = std::min(left, positions[v].x);
            right = std::max(right, positions[v].x);
          }
        positions[u] = {left <= right ? (left + right) * 0.5f : lane++,
                        graph.nodes[u].position.y};
      }
      lane += 1; // Keep disconnected components apart.
    }
  // Resolve remaining same-level coincidences in networks without changing y.
  std::map<float, std::vector<unsigned>> levels;
  for (unsigned i = 0; i < n; ++i)
    levels[positions[i].y].push_back(i);
  for (auto &[height, ids] : levels) {
    (void)height;
    std::stable_sort(ids.begin(), ids.end(), [&](unsigned a, unsigned b) {
      return positions[a].x < positions[b].x;
    });
    for (size_t k = 1; k < ids.size(); ++k)
      positions[ids[k]].x =
          std::max(positions[ids[k]].x, positions[ids[k - 1]].x + 0.35f);
  }
  float low = std::numeric_limits<float>::infinity(), high = -low;
  for (const auto &p : positions) {
    low = std::min(low, p.x);
    high = std::max(high, p.x);
  }
  for (auto &p : positions)
    p.x = high > low ? (p.x - low) / (high - low) * 2.0f - 1.0f : 0;
  return positions;
}

glm::vec4 GraphView2D::bounds(float minimum, float maximum) const {
  const glm::vec2 extent(2.7f,
                         (maximum > minimum ? maximum - minimum : 1.f) * 1.26f);
  const auto center =
      glm::vec2(0, (minimum + maximum) * 0.5f) + offset * extent;
  const auto half = extent / (2 * zoom);
  return {center.x - half.x, center.x + half.x, center.y - half.y,
          center.y + half.y};
}
glm::vec2 GraphView2D::position(glm::vec2 pixel, glm::vec2 size, float minimum,
                                float maximum) const {
  const auto b = bounds(minimum, maximum);
  return {b.x + (b.y - b.x) * pixel.x / size.x,
          b.w - (b.w - b.z) * pixel.y / size.y};
}
void GraphView2D::pan(glm::vec2 pixels, glm::vec2 size) {
  if (size.x > 0 && size.y > 0)
    offset += glm::vec2(-pixels.x / size.x, pixels.y / size.y) / zoom;
}
void GraphView2D::zoomAt(float factor, glm::vec2 pixel, glm::vec2 size) {
  if (size.x <= 0 || size.y <= 0 || !std::isfinite(factor) || factor <= 0)
    return;
  const auto anchor =
      glm::vec2(pixel.x / size.x - 0.5f, 0.5f - pixel.y / size.y);
  const auto before = offset + anchor / zoom;
  zoom = std::clamp(zoom * factor, 1.f, 128.f);
  offset = before - anchor / zoom;
}
void GraphView2D::focus(glm::vec2 point, float minimum, float maximum) {
  offset =
      (point - glm::vec2(0, (minimum + maximum) * 0.5f)) /
      glm::vec2(2.7f, (maximum > minimum ? maximum - minimum : 1.f) * 1.26f);
  zoom = std::max(4.f, zoom);
}

} // namespace topology
