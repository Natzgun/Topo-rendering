#pragma once
#include <glm/glm.hpp>
#include <cstdint>
#include <vector>

namespace topology {
// Triangle soup in the cropped CT's voxel coordinates. Labels select materials,
// never scalar values. The affine used by VolumeRenderer registers these meshes.
struct LabelSurfaceVertex {
  glm::vec3 position;
  unsigned label;
};
std::vector<LabelSurfaceVertex> labelSurface(
    glm::ivec3 dimensions, const std::vector<uint8_t> &labels,
    std::size_t maxVertices = 6000000);
} // namespace topology
