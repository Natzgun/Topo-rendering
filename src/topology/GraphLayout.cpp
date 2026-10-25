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

std::vector<glm::vec3> graphLayout3D(const Graph &graph, float minimum,
                                     float maximum) {
  std::vector<glm::vec3> positions;
  const float range = std::max(0.001f, maximum - minimum);
  const size_t count = graph.nodes.size();
  positions.reserve(count);
  for (size_t i = 0; i < count; ++i) {
    const float angle = static_cast<float>(i) * 2.39996323f;
    const float radius =
        1.6f * std::sqrt((i + 0.5f) / std::max(size_t(1), count));
    positions.push_back(
        {radius * std::cos(angle),
         3.f * (graph.nodes[i].position.y - minimum) / range - 1.5f,
         radius * std::sin(angle)});
  }
  // Bounded relaxation: local repulsion avoids an all-pairs cost on large CT
  // graphs.
  constexpr float cell = 0.28f;
  for (int iteration = 0; iteration < 48; ++iteration) {
    std::map<std::array<int, 3>, std::vector<unsigned>> buckets;
    const auto key = [](glm::vec3 p) {
      return std::array<int, 3>{static_cast<int>(std::floor(p.x / cell)),
                                static_cast<int>(std::floor(p.y / cell)),
                                static_cast<int>(std::floor(p.z / cell))};
    };
    for (unsigned i = 0; i < count; ++i)
      buckets[key(positions[i])].push_back(i);
    std::vector<glm::vec3> forces(count, glm::vec3(0));
    for (unsigned i = 0; i < count; ++i) {
      const auto k = key(positions[i]);
      for (int x = -1; x <= 1; ++x)
        for (int y = -1; y <= 1; ++y)
          for (int z = -1; z <= 1; ++z) {
            const auto found = buckets.find({k[0] + x, k[1] + y, k[2] + z});
            if (found == buckets.end())
              continue;
            unsigned sampled = 0;
            for (unsigned j : found->second) {
              if (sampled++ >= 32)
                break;
              if (i == j)
                continue;
              auto delta = positions[i] - positions[j];
              const float distance = glm::length(delta);
              delta.y = 0;
              if (distance > 0.0001f && distance < cell)
                forces[i] += delta / distance * (cell - distance) * 0.12f;
            }
          }
    }
    std::vector<unsigned> degree(count, 0);
    for (const auto &e : graph.edges) {
      auto delta = positions.at(e.to) - positions.at(e.from);
      delta.y = 0;
      forces[e.from] += delta * 0.015f;
      forces[e.to] -= delta * 0.015f;
      ++degree[e.from];
      ++degree[e.to];
    }
    for (unsigned i = 0; i < count; ++i) {
      auto move =
          forces[i] / std::sqrt(static_cast<float>(std::max(1u, degree[i])));
      const float length = glm::length(move);
      if (length > 0.04f)
        move *= 0.04f / length;
      positions[i] += move;
    }
  }
  float extent = 0;
  for (const auto &p : positions)
    extent = std::max(extent, std::max(std::abs(p.x), std::abs(p.z)));
  if (extent > 0.0001f)
    for (auto &p : positions) {
      p.x *= 1.65f / extent;
      p.z *= 1.65f / extent;
    }
  return positions;
}

int pickGraphNode(const std::vector<glm::vec3> &positions,
                  const glm::mat4 &matrix, glm::vec2 size, glm::vec2 pixel,
                  float radius) {
  int selected = -1;
  float depth = std::numeric_limits<float>::infinity();
  if (size.x <= 0 || size.y <= 0)
    return selected;
  for (unsigned i = 0; i < positions.size(); ++i) {
    const auto clip = matrix * glm::vec4(positions[i], 1);
    if (clip.w <= 0)
      continue;
    const auto ndc = glm::vec3(clip) / clip.w;
    if (std::abs(ndc.x) > 1 || std::abs(ndc.y) > 1 || std::abs(ndc.z) > 1)
      continue;
    const auto screen = glm::vec2(ndc.x + 1, 1 - ndc.y) * 0.5f * size;
    if (glm::length(screen - pixel) <= radius && ndc.z < depth) {
      selected = static_cast<int>(i);
      depth = ndc.z;
    }
  }
  return selected;
}
} // namespace topology
