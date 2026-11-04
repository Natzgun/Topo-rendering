#pragma once
#include <glm/glm.hpp>
#include <array>

namespace topology {
// Display state only. Dataset labels are not scalar values or topology masks.
struct SegmentationGuide {
  bool enabled = false, slice = true, volume = true;
  float opacity = .45f;
  std::array<bool, 7> visible{{false, true, true, true, true, true, true}};
  std::array<glm::vec3, 7> colors{{
      {0, 0, 0}, {.15f, .8f, .75f}, {1.f, .25f, .55f},
      {.4f, .6f, 1.f}, {1.f, .65f, .2f}, {.7f, .4f, 1.f}, {.8f, .85f, .3f}}};
};
} // namespace topology
