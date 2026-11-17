#pragma once
#include <glm/glm.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace topology {
// RGB and extinction (mm^-1), not opacity per ray-marching sample.
// Knot positions are uniform within a scalar domain. Local overrides may pin
// that domain; absent a domain, the explicit shared window/level is used.
struct TransferFunction {
  struct Domain {
    float center = 40, width = 400;
  };
  std::optional<Domain> domain;
  std::array<glm::vec4, 5> points{{
      {0.12f, 0.22f, 0.32f, 0.f},
      {0.35f, 0.48f, 0.56f, 0.015f},
      {0.72f, 0.43f, 0.36f, 0.06f},
      {0.90f, 0.72f, 0.57f, 0.14f},
      {0.98f, 0.94f, 0.85f, 0.28f},
  }};

  // Illustrative soft-tissue appearance at level 40 / window 400 HU.
  // Not a material classifier or a copy of a vendor's clinical preset.
  static TransferFunction softTissue() {
    TransferFunction tf;
    tf.points = {{{0.35f, 0.16f, 0.12f, 0.f},
                  {0.68f, 0.36f, 0.27f, 0.005f},
                  {0.88f, 0.62f, 0.48f, 0.30f},
                  {0.95f, 0.79f, 0.64f, 0.55f},
                  {1.00f, 0.94f, 0.83f, 0.75f}}};
    return tf;
  }

  glm::vec4 sample(float value) const {
    const float x = std::clamp(value, 0.f, 1.f) * (points.size() - 1);
    const auto i = std::min(static_cast<std::size_t>(x), points.size() - 2);
    return glm::mix(points[i], points[i + 1], x - i);
  }
  Domain scalarDomain(float sharedCenter, float sharedWidth) const {
    const auto result = domain.value_or(Domain{sharedCenter, sharedWidth});
    if (!std::isfinite(result.center) || !std::isfinite(result.width) || result.width < 1)
      throw std::invalid_argument("TF domain requires finite level and window >= 1");
    return result;
  }
  glm::vec4 sampleScalar(long double value, float sharedCenter, float sharedWidth) const {
    const auto d = scalarDomain(sharedCenter, sharedWidth);
    return sample(float(std::clamp((value - d.center)/d.width + .5L, 0.L, 1.L)));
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
