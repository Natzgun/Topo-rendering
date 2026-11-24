#pragma once
#include "topology/medical/Volume.hpp"
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

namespace topology {

// Analysis field (raw, Gaussian or BM4D) written offline on the CT grid.
struct AnalysisFieldInfo {
  std::string path, name, sha256;
};
// Replaces volume.density with the field after checking dimensions and the
// physical affine (0.001 mm at the grid corners). The tree, the branch query,
// the GPU classification and the transfer function then all use the field.
AnalysisFieldInfo applyAnalysisField(MedicalVolume &volume, const std::filesystem::path &field,
                                     bool assumeUnspecifiedMm);

// What the viewer opens: a CT-ORG/LiST case (directory + number) or a loose CT
// file (e.g. TotalSegmentator ct.nii.gz), optionally with an analysis field.
struct MedicalSource {
  std::string directory;
  int caseNumber = -1;
  std::string ctFile, analysisField;
  bool assumeUnspecifiedMm = true; // Only for loose files whose header has no units.
};
// A loose CT whose sibling folder segmentations/ holds TotalSegmentator masks gets
// them as labels 1..6 (anatomical groups) for the viewer's reference annotations.
MedicalVolume loadMedicalSource(const MedicalSource &source);
// 1 abdominal organs, 2 heart and vessels, 3 lungs and airway, 4 bone, 5 muscle, 6 other.
int totalSegmentatorGroup(const std::string &structure);
// Rounds an analysis field to `step` HU (no-op for raw HU). Only the trilinear viewer
// needs it: its exact GPU classifier certifies integer HU quickly but stalls on
// arbitrary binary fractions (black frames on a 3.8 M-voxel box).
void quantizeAnalysisField(MedicalVolume &volume, float step);

// Reference masks are evaluation-only: they never build the tree or choose branches.
struct ReferenceStructure {
  std::string name;
  std::vector<unsigned> sourceIds; // Sorted and unique, x fastest.
  std::string status = "ok";       // "not evaluable: <reason>" otherwise.
  bool evaluable() const { return status == "ok"; }
};
struct ReferenceOverlap {
  std::string a, b; // In request order.
  std::size_t voxels = 0;
};
struct ReferenceCaseOptions {
  std::optional<std::filesystem::path> analysisField;
  // TotalSegmentator v2 headers leave xyzt_units at 0 although spacing is in mm.
  bool assumeUnspecifiedMm = false;
};
struct ReferenceCase {
  MedicalVolume volume; // density = raw HU or the analysis field.
  std::vector<ReferenceStructure> structures;
  std::vector<ReferenceOverlap> overlaps; // Reported, never resolved.
  std::string ctPath, ctSha256, fieldPath, fieldSha256;
  bool unitsAssumedMm = false;
};

// Loads <segmentationDir>/<name>.nii.gz for every requested name. Missing or
// empty masks stay in the result as "not evaluable"; a mask on another grid throws.
ReferenceCase loadReferenceCase(const std::filesystem::path &ct, const std::filesystem::path &segmentationDir,
                                const std::vector<std::string> &names,
                                const ReferenceCaseOptions &options = {});
// Structure names available in a segmentation directory (file stems), sorted.
std::vector<std::string> listReferenceStructures(const std::filesystem::path &segmentationDir);

} // namespace topology
