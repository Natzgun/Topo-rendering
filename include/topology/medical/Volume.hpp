#pragma once
#include <glm/glm.hpp>
#include <cstdint>
#include <string>
#include <vector>

namespace topology {

enum class ScalarField { Hounsfield, SuperiorHeight };

struct MedicalVolume {
  glm::ivec3 dimensions{};
  glm::mat4 voxelToPatient{1};
  std::vector<float> density;
  std::vector<uint8_t> labels;
  std::vector<int> organs;
  bool listSegmentation = false;
};

// Cropped in index space without resampling. sourceIds retain original CT
// indices.
struct OrganVolume {
  glm::ivec3 dimensions{}, offset{};
  glm::mat4 voxelToPatient{1};
  std::vector<float> density, scalar;
  std::vector<uint8_t> mask;
  // Optional display-only context, never part of the selected organ topology.
  std::vector<uint8_t> contextMask;
  std::vector<unsigned> sourceIds;
  float minimum = 0, maximum = 1;
  unsigned count = 0;
  int label = 0;
  glm::ivec3 coordinates(unsigned index) const;
  unsigned index(glm::ivec3 p) const;
  void setField(ScalarField field);
  template <class F> void neighbors(unsigned id, F visit) const {
    const auto p = coordinates(id);
    for (int axis = 0; axis < 3; ++axis) {
      for (int sign : {-1, 1}) {
        auto q = p;
        q[axis] += sign;
        if (q[axis] < 0 || q[axis] >= dimensions[axis])
          continue;
        const auto next = index(q);
        if (mask[next])
          visit(next);
      }
    }
  }
};

MedicalVolume loadMedicalVolume(const std::string &directory);
OrganVolume cropOrgan(const MedicalVolume &volume, int label,
                       ScalarField field, int contextLabel = 0);
const char *organName(int label);
const char *organName(const MedicalVolume &volume, int label);
} // namespace topology
