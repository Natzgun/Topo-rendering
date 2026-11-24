#pragma once

#include "topology/medical/Volume.hpp"
#include <filesystem>
#include <optional>

namespace topology {

// Deliberately separate from the viewer's HU pipeline.
enum class ResearchSequence { Ct, Flair, Mra };
struct ResearchSeries {
  ResearchSequence sequence;
  std::optional<unsigned> channel;
  std::filesystem::path image;
  glm::ivec3 dimensions;
  glm::mat4 voxelToPatient;
  std::vector<float> original;
};
struct ResearchNormalization {
  double median = 0, iqr = 1;
  std::size_t samples = 0;
  float apply(float value) const;
};

// assumeUnspecifiedMm is an explicit opt-in for headers whose xyzt_units is 0
// (e.g. TotalSegmentator v2); callers must record that they used it.
ResearchSeries loadResearchSeries(const std::filesystem::path &image, ResearchSequence sequence,
                                  std::optional<unsigned> channel = {}, bool assumeUnspecifiedMm = false);
// Explicit opt-in for aligned masks whose NIfTI header omits spatial units.
std::vector<uint8_t> loadResearchLabels(const ResearchSeries &series,
    const std::filesystem::path &path, bool assumeUnspecifiedMm = false);
ResearchNormalization calibrateResearchSeries(const ResearchSeries &series,
    std::optional<VolumeBox> calibrationBox = {}, bool documentedZeroBackground = false);
std::string researchFileSha256(const std::filesystem::path &path);
// Writes a new binary .nii.gz on the full native grid. IDs must be sorted and
// unique (x fastest). The coded sform is copied in mm, including shear.
void writeResearchMask(const ResearchSeries &series, const std::vector<unsigned> &sourceIds,
                       const std::filesystem::path &path);
// Signal in density, normalized field in scalar, and no annotation in the analysis domain.
OrganVolume researchAnalysisBox(const ResearchSeries &series, const VolumeBox &box,
                                const ResearchNormalization &normalization);

} // namespace topology
