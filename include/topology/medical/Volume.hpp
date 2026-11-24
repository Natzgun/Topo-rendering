#pragma once
#include <glm/glm.hpp>
#include <cstdint>
#include <string>
#include <vector>

namespace topology {

enum class ScalarField { Hounsfield, SuperiorHeight, LocalContrast };
inline const char *scalarFieldUnit(ScalarField field) {
  return field == ScalarField::SuperiorHeight ? "mm" : field == ScalarField::LocalContrast ? "HU relative to surroundings" : "HU";
}

struct MedicalVolume {
  glm::ivec3 dimensions{};
  glm::mat4 voxelToPatient{1};
  std::vector<float> density;
  std::vector<uint8_t> labels;
  std::vector<int> organs;
  bool listSegmentation = false;
  int caseNumber = -1;
  std::string ctFile, labelsFile;
  // File name of the analysis field that replaced density; empty for raw HU.
  std::string analysisField;
  // Names of labels 0..N when they are not CT-ORG/LiST organs (e.g. TotalSegmentator groups).
  std::vector<std::string> labelNames;
  std::vector<std::string> skippedLabels; // Masks that could not be read, with the reason.
  // Original HU when an analysis field replaced density (readouts only); empty otherwise.
  std::vector<float> rawDensity;
};

// Cropped in index space without resampling. sourceIds retain original CT
// indices.
struct OrganVolume {
  glm::ivec3 dimensions{}, offset{};
  glm::mat4 voxelToPatient{1};
  std::vector<float> density, scalar;
  // Displayed HU when density holds an analysis field (DVR, TF, slice); empty = density.
  std::vector<float> renderDensity;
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

// Auto (-1) prefers case 8 when present, otherwise the first CT case.
std::vector<int> availableMedicalCases(const std::string &directory);
MedicalVolume loadMedicalVolume(const std::string &directory, int caseNumber = -1);
// Index-aligned box: low inclusive, high exclusive. All samples are retained,
// including background and other labels; no masking or resampling is applied.
struct VolumeBox { glm::ivec3 low{}, high{}; };
VolumeBox organVolumeBox(const MedicalVolume &volume, int label, float marginMm,
                         bool includeRelatedLabels = true);
MedicalVolume cropMedicalVolume(const MedicalVolume &volume, const VolumeBox &box);
// Filled rectangular domain for discrete algorithms. sourceIds refer to
// the original CT; segmentation labels do not exclude any sample in the box.
OrganVolume cropRectangularVolume(const MedicalVolume &volume, const VolumeBox &box,
                                  ScalarField field);
OrganVolume cropOrgan(const MedicalVolume &volume, int label,
                       ScalarField field, int contextLabel = 0);
const char *organName(int label);
const char *organName(const MedicalVolume &volume, int label);
} // namespace topology
