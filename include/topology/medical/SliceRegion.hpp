#pragma once
#include <glm/glm.hpp>
#include <algorithm>
#include <cmath>
#include <optional>
#include <vector>
#include <cstdint>
#include <limits>
#include <stdexcept>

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
  glm::ivec3 low{}, high{}; // Inclusive native centers; gestures start on one k slice.
  bool contains(glm::ivec3 p) const {
    return glm::all(glm::greaterThanEqual(p, low)) && glm::all(glm::lessThanEqual(p, high));
  }
};
// Display-only, four-connected component of one dataset label on one CT slice.
struct SliceLabelComponent {
  SliceRegion bounds;
  glm::ivec2 dimensions{};
  uint8_t label = 0;
  unsigned samples = 0;
  std::vector<uint8_t> mask;
  bool contains(glm::ivec3 p) const {
    return bounds.contains(p) && mask.at(std::size_t(p.y)*dimensions.x + p.x) != 0;
  }
};
template <class LabelAt>
std::optional<SliceLabelComponent> sliceLabelComponent(glm::ivec2 dimensions,
    int slice, glm::ivec2 seed, LabelAt labelAt) {
  if (dimensions.x <= 0 || dimensions.y <= 0 || slice < 0 ||
      std::size_t(dimensions.x) > std::numeric_limits<unsigned>::max() / unsigned(dimensions.y))
    throw std::invalid_argument("Invalid guided slice dimensions");
  if (glm::any(glm::lessThan(seed, glm::ivec2(0))) ||
      glm::any(glm::greaterThanEqual(seed, dimensions))) return std::nullopt;
  const uint8_t label = labelAt(glm::ivec3(seed, slice));
  if (!label) return std::nullopt;
  SliceLabelComponent result{{glm::ivec3(seed, slice), glm::ivec3(seed, slice)},
                            dimensions, label, 0, {}};
  result.mask.resize(std::size_t(dimensions.x)*dimensions.y);
  const auto index = [dimensions](glm::ivec2 p) { return unsigned(p.y)*dimensions.x + p.x; };
  std::vector<unsigned> queue{index(seed)};
  result.mask[queue.front()] = 1;
  for (std::size_t i = 0; i < queue.size(); ++i) {
    const glm::ivec2 p(queue[i] % dimensions.x, queue[i] / dimensions.x);
    result.bounds.low = glm::min(result.bounds.low, glm::ivec3(p, slice));
    result.bounds.high = glm::max(result.bounds.high, glm::ivec3(p, slice));
    for (const auto delta : {glm::ivec2(-1, 0), glm::ivec2(1, 0),
                             glm::ivec2(0, -1), glm::ivec2(0, 1)}) {
      const auto q = p + delta;
      if (glm::any(glm::lessThan(q, glm::ivec2(0))) ||
          glm::any(glm::greaterThanEqual(q, dimensions))) continue;
      const auto next = index(q);
      if (!result.mask[next] && labelAt(glm::ivec3(q, slice)) == label) {
        result.mask[next] = 1;
        queue.push_back(next);
      }
    }
  }
  result.samples = static_cast<unsigned>(queue.size());
  return result;
}
// ownerAt returns nullopt for samples outside the algorithm's domain.
template <class OwnerAt>
std::vector<uint8_t> sliceRegionMatches(const SliceRegion &region, unsigned ownerCount,
                                       OwnerAt ownerAt) {
  std::vector<uint8_t> result(ownerCount, 0);
  for (int z = region.low.z; z <= region.high.z; ++z)
    for (int y = region.low.y; y <= region.high.y; ++y)
      for (int x = region.low.x; x <= region.high.x; ++x)
        if (const auto owner = ownerAt(glm::ivec3(x, y, z))) result.at(*owner) = 1;
  return result;
}
} // namespace topology
