#pragma once
#include "topology/medical/Volume.hpp"
#include <filesystem>
#include <optional>
#include <utility>

namespace topology {
// Uses native HU and the analysis mask, never annotation labels. A positive
// radius constrains the connected flood in patient space; zero is unlimited.
std::vector<uint8_t> selectHuInterval(const OrganVolume &volume, float low, float high,
    std::optional<glm::ivec3> connectedSeed = std::nullopt, float radiusMm = 0);

struct LesionReference {
  glm::ivec3 dimensions{}, seed{}; // Original CT coordinates, not crop coordinates.
  unsigned label = 0;
  std::vector<unsigned> sourceIds; // Sorted, unique, one 6-connected label component.
};
LesionReference medicalLabelComponent(const MedicalVolume &source, glm::ivec3 seed, unsigned label);
struct SelectionMetrics {
  std::size_t selected = 0, intersection = 0, reference = 0, referenceInDomain = 0;
  double voxelMm3 = 0;
  double coverage = 0, coverageInDomain = 0, dice = 0, domainFraction = 0;
  std::optional<double> purity;
  std::size_t outside() const { return selected - intersection; }
};
// Full-lesion denominators are retained even when the analysis box clips it.
SelectionMetrics evaluateMedicalSelection(const MedicalVolume &source, const OrganVolume &volume,
    const std::vector<uint8_t> &selection, const LesionReference &reference);
std::string medicalStudyFingerprint(const MedicalVolume &source);

struct StudyProtocol {
  std::string trial = "trial", method, algorithm, interpolant, roiMode, notes;
  glm::ivec3 seed{};
  float huLow = 0, huHigh = 0, overlap = 0, detailThreshold = 0;
  std::optional<double> radiusMm;
  int intervals = 0, detailCriterion = 0, field = 0;
  bool guideVisible = false, labelAssistedRoi = false, usedReferenceForTuning = true;
  std::vector<unsigned> regionIds;
  std::size_t selectionEdits = 0;
  std::optional<double> elapsedSeconds;
  float windowCenter = 40, windowWidth = 400, opacity = 1, contextOpacity = 1;
  float yaw = 0, pitch = 0, distance = 0, stepVoxels = .5f;
};
struct StudyRecord {
  std::string capturedAt, datasetDirectory, sourceFingerprint, ctFile, labelsFile;
  int caseNumber = -1;
  glm::ivec3 sourceDimensions{}, cropOffset{}, cropDimensions{}, referenceSeed{};
  unsigned referenceLabel = 0, referenceAnchor = 0;
  StudyProtocol protocol;
  SelectionMetrics metrics;
  // [first crop-native index, run length]; enough to reproduce arbitrary unions.
  std::vector<std::pair<unsigned, unsigned>> selectionRuns;
};
StudyRecord captureMedicalStudy(const MedicalVolume &source, const OrganVolume &volume,
    const std::vector<uint8_t> &selection, const LesionReference &reference,
    StudyProtocol protocol, const std::string &datasetDirectory, const std::string &fingerprint);
// Publishes a unique directory containing results.csv and results.json.
// Does not overwrite previous exports or append a partly written row to them.
std::filesystem::path exportMedicalStudy(const std::vector<StudyRecord> &records,
                                        const std::filesystem::path &directory);
} // namespace topology
