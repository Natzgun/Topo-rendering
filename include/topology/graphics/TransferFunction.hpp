#pragma once
#include <glm/glm.hpp>
#include <algorithm>
#include <array>
#include <cmath>

namespace topology {
// RGB and extinction (mm^-1), not opacity per ray-marching sample.
// Knot positions are fixed in window-normalized HU space.
struct TransferFunction {
  std::array<glm::vec4, 5> points{{
      {0.12f, 0.22f, 0.32f, 0.f},
      {0.35f, 0.48f, 0.56f, 0.015f},
      {0.72f, 0.43f, 0.36f, 0.06f},
      {0.90f, 0.72f, 0.57f, 0.14f},
      {0.98f, 0.94f, 0.85f, 0.28f},
  }};

  glm::vec4 sample(float value) const {
    const float x = std::clamp(value, 0.f, 1.f) * (points.size() - 1);
    const auto i = std::min(static_cast<std::size_t>(x), points.size() - 2);
    return glm::mix(points[i], points[i + 1], x - i);
  }

  static float opacity(float extinction, float distanceMm, float scale) {
    return -std::expm1(-std::max(0.f, extinction) * std::max(0.f, distanceMm) *
                       std::max(0.f, scale));
  }

  static constexpr std::size_t tableSize = 512;
  std::array<glm::vec4, tableSize> table() const {
    std::array<glm::vec4, tableSize> result{};
    for (std::size_t i = 0; i < result.size(); ++i)
      result[i] = sample(static_cast<float>(i) / (result.size() - 1));
    return result;
  }
};
} // namespace topology
