#pragma once
#include <glm/glm.hpp>
#include <algorithm>
#include <cmath>
#include <optional>
#include <vector>
#include <cstdint>

namespace topology {
// Coordinates match the native CT slice shader, including physical letterboxing.
inline glm::vec2 sliceScreenUv(glm::vec2 sampleUv, float aspectCorrection) {
  auto p = sampleUv - .5f;
  if (aspectCorrection > 1) p.x /= aspectCorrection;
  else p.y *= aspectCorrection;
  return p + .5f;
}
inline std::optional<glm::ivec2> sliceNativeSample(glm::vec2 screenUv,
    glm::ivec2 dimensions, float aspectCorrection, bool clamp = false) {
  auto p = screenUv - .5f;
  if (aspectCorrection > 1) p.x *= aspectCorrection;
  else p.y /= aspectCorrection;
  p += .5f;
  if (!clamp && (p.x < 0 || p.y < 0 || p.x > 1 || p.y > 1)) return std::nullopt;
  // Clamp in floating point before conversion (mouse-outside-window sentinels
  // can be far outside the range of an integer).
  p = glm::clamp(p, glm::vec2(0), glm::vec2(1));
  return glm::clamp(glm::ivec2(glm::floor(p * glm::vec2(dimensions))),
                    glm::ivec2(0), dimensions - 1);
}
struct SliceRegion {
  glm::ivec3 low{}, high{}; // Inclusive native sample centers, on one k slice.
  bool contains(glm::ivec3 p) const {
    return glm::all(glm::greaterThanEqual(p, low)) && glm::all(glm::lessThanEqual(p, high));
  }
};
// ownerAt returns nullopt for samples outside the algorithm's domain.
template <class OwnerAt>
std::vector<uint8_t> sliceRegionMatches(const SliceRegion &region, unsigned ownerCount,
                                       OwnerAt ownerAt) {
  std::vector<uint8_t> result(ownerCount, 0);
  for (int y = region.low.y; y <= region.high.y; ++y)
    for (int x = region.low.x; x <= region.high.x; ++x)
      if (const auto owner = ownerAt(glm::ivec3(x, y, region.low.z))) result.at(*owner) = 1;
  return result;
}
} // namespace topology
