#include "topology/graphics/VolumeLighting.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace topology {
std::vector<glm::vec2> volumeLightingField(const OrganVolume &volume) {
  const auto dimensions = volume.dimensions;
  if (dimensions.x < 1 || dimensions.y < 1 || dimensions.z < 1)
    throw std::invalid_argument("Lighting field requires positive dimensions");
  const size_t count = size_t(dimensions.x) * dimensions.y * dimensions.z;
  const auto &scalar = volume.scalar.empty() ? volume.density : volume.scalar;
  if (scalar.size() != count || volume.mask.size() != count)
    throw std::invalid_argument("Lighting field does not match volume dimensions");
  glm::vec3 spacing;
  for (int axis = 0; axis < 3; ++axis) {
    spacing[axis] = glm::length(glm::vec3(volume.voxelToPatient[axis]));
    if (!std::isfinite(spacing[axis]) || spacing[axis] <= 0)
      throw std::invalid_argument("Lighting field requires finite voxel spacing");
  }
  const float sigma =
      std::max(1.f, .5f * std::max({spacing.x, spacing.y, spacing.z}));
  const std::array<size_t, 3> strides{
      1, size_t(dimensions.x), size_t(dimensions.x) * dimensions.y};
  std::vector<glm::vec2> field(count, glm::vec2(0)), filtered(count);
  for (size_t i = 0; i < count; ++i)
    if (volume.mask[i])
      field[i] = {scalar[i], 1};

  // Separable convolution is performed once at upload, never per ray sample.
  // Both channels use identical weights; their ratio preserves constant scalar
  // values even at the organ edge. Outside the crop contributes zero coverage.
  for (int axis = 0; axis < 3; ++axis) {
    const int radius = int(std::min(float(dimensions[axis] - 1),
                                    std::ceil(3 * sigma / spacing[axis])));
    std::vector<float> weights(2 * radius + 1);
    float total = 0;
    for (int k = -radius; k <= radius; ++k) {
      const float distance = k * spacing[axis] / sigma;
      weights[k + radius] = std::exp(-.5f * distance * distance);
      total += weights[k + radius];
    }
    for (auto &weight : weights)
      weight /= total;
    const size_t stride = strides[axis];
    for (size_t i = 0; i < count; ++i) {
      const int coordinate = int((i / stride) % dimensions[axis]);
      const size_t base = i - coordinate * stride;
      glm::vec2 value(0);
      for (int neighbor = std::max(0, coordinate - radius);
           neighbor <= std::min(dimensions[axis] - 1, coordinate + radius);
           ++neighbor)
        value += weights[neighbor - coordinate + radius] *
                 field[base + neighbor * stride];
      filtered[i] = value;
    }
    field.swap(filtered);
  }
  return field;
}
} // namespace topology
