#include "topology/medical/ReferenceCase.hpp"
#include "topology/medical/ResearchSeries.hpp"
#include <algorithm>
#include <array>
#include <future>
#include <cmath>
#include <cstdio>
#include <stdexcept>

namespace topology {
namespace {
void requireSameGrid(glm::ivec3 dimensions, const glm::mat4 &affine, glm::ivec3 otherDimensions,
                     const glm::mat4 &otherAffine, const std::string &what) {
  if (dimensions != otherDimensions) throw std::runtime_error(what + " has different dimensions than the CT");
  // Compare the physical displacement at the extreme sample centres.
  for (int corner = 0; corner < 8; ++corner) {
    glm::vec4 p{0, 0, 0, 1};
    for (int a = 0; a < 3; ++a)
      if (corner & (1 << a)) p[a] = float(dimensions[a] - 1);
    if (glm::length(glm::vec3((otherAffine - affine) * p)) > 0.001f)
      throw std::runtime_error(what + " has a different affine than the CT");
  }
}
std::size_t intersection(const std::vector<unsigned> &a, const std::vector<unsigned> &b) {
  if (a.empty() || b.empty() || a.back() < b.front() || b.back() < a.front()) return 0;
  std::size_t count = 0;
  for (auto i = a.begin(), j = b.begin(); i != a.end() && j != b.end();) {
    if (*i < *j) ++i;
    else if (*j < *i) ++j;
    else ++count, ++i, ++j;
  }
  return count;
}
} // namespace

AnalysisFieldInfo applyAnalysisField(MedicalVolume &volume, const std::filesystem::path &field,
                                     bool assumeUnspecifiedMm) {
  auto decoded = loadResearchSeries(field, ResearchSequence::Ct, {}, assumeUnspecifiedMm);
  requireSameGrid(volume.dimensions, volume.voxelToPatient, decoded.dimensions, decoded.voxelToPatient,
                  "Analysis field " + field.filename().string());
  if (volume.rawDensity.empty()) volume.rawDensity = std::move(volume.density);
  volume.density = std::move(decoded.original);
  volume.analysisField = field.filename().string();
  return {field.string(), field.filename().string(), researchFileSha256(field)};
}

int totalSegmentatorGroup(const std::string &name) {
  const auto has = [&](const char *part) { return name.find(part) != std::string::npos; };
  const auto starts = [&](const char *prefix) { return name.rfind(prefix, 0) == 0; };
  if (starts("lung_") || name == "trachea") return 3;
  if (starts("rib_") || starts("vertebrae_") || name == "sternum" || starts("clavicula") || starts("scapula") ||
      starts("hip_") || starts("femur") || starts("humerus") || name == "sacrum" || name == "skull" ||
      name == "costal_cartilages")
    return 4;
  if (starts("autochthon") || starts("gluteus") || starts("iliopsoas")) return 5;
  if (name == "heart" || name == "aorta" || has("vena") || has("artery") || has("vein") || has("trunk") ||
      starts("atrial_appendage") || starts("iliac_"))
    return 2;
  if (name == "liver" || name == "spleen" || starts("kidney") || name == "pancreas" || name == "gallbladder" ||
      name == "stomach" || starts("adrenal_gland") || name == "duodenum" || name == "colon" ||
      name == "small_bowel" || name == "urinary_bladder" || name == "prostate")
    return 1;
  return 6;
}

namespace {
void loadTotalSegmentatorGroups(MedicalVolume &volume, const std::filesystem::path &directory, bool assumeMm) {
  ResearchSeries grid{ResearchSequence::Ct, {}, volume.ctFile, volume.dimensions, volume.voxelToPatient, {}};
  grid.original.resize(volume.density.size());
  const auto names = listReferenceStructures(directory);
  volume.labels.assign(volume.density.size(), 0);
  // Read masks in parallel (117 files per case); assign groups in a fixed order.
  std::vector<std::future<std::vector<uint8_t>>> masks;
  const std::size_t batch = 8;
  for (std::size_t start = 0; start < names.size(); start += batch) {
    masks.clear();
    for (std::size_t i = start; i < std::min(names.size(), start + batch); ++i)
      masks.push_back(std::async(std::launch::async, [&, i] {
        return loadResearchLabels(grid, directory / (names[i] + ".nii.gz"), assumeMm);
      }));
    for (std::size_t i = start; i < std::min(names.size(), start + batch); ++i) {
      std::vector<uint8_t> mask;
      try {
        mask = masks[i - start].get();
      } catch (const std::exception &e) { // A broken mask must not prevent opening the CT.
        volume.skippedLabels.push_back(names[i] + ": " + e.what());
        continue;
      }
      const auto group = std::uint8_t(totalSegmentatorGroup(names[i]));
      for (std::size_t v = 0; v < mask.size(); ++v)
        if (mask[v] && !volume.labels[v]) volume.labels[v] = group; // First mask wins on overlaps.
    }
  }
  std::array<bool, 7> present{};
  for (auto label : volume.labels) present[label] = true;
  for (int g = 1; g <= 6; ++g)
    if (present[g]) volume.organs.push_back(g);
  volume.labelNames = {"Background", "Abdominal organs", "Heart and vessels", "Lungs and airway", "Bone",
                       "Muscle", "Other"};
  volume.labelsFile = directory.string();
}
} // namespace

MedicalVolume loadMedicalSource(const MedicalSource &source) {
  MedicalVolume volume;
  if (!source.ctFile.empty()) {
    auto series = loadResearchSeries(source.ctFile, ResearchSequence::Ct, {}, source.assumeUnspecifiedMm);
    volume.dimensions = series.dimensions;
    volume.voxelToPatient = series.voxelToPatient;
    volume.density = std::move(series.original);
    volume.ctFile = source.ctFile;
    const auto segmentations = std::filesystem::path(source.ctFile).parent_path() / "segmentations";
    if (std::filesystem::is_directory(segmentations))
      loadTotalSegmentatorGroups(volume, segmentations, source.assumeUnspecifiedMm);
  } else volume = loadMedicalVolume(source.directory, source.caseNumber);
  if (!source.analysisField.empty()) applyAnalysisField(volume, source.analysisField, source.assumeUnspecifiedMm);
  return volume;
}

void quantizeAnalysisField(MedicalVolume &volume, float step) {
  if (volume.analysisField.empty() || !(step > 0)) return; // Raw HU is already integer-valued.
  for (auto &v : volume.density) v = std::round(v / step) * step;
  char suffix[32];
  std::snprintf(suffix, sizeof suffix, " (%g HU)", double(step));
  volume.analysisField += suffix;
}

ReferenceCase loadReferenceCase(const std::filesystem::path &ct, const std::filesystem::path &segmentationDir,
                                const std::vector<std::string> &names, const ReferenceCaseOptions &options) {
  auto series = loadResearchSeries(ct, ResearchSequence::Ct, {}, options.assumeUnspecifiedMm);
  ReferenceCase result;
  result.ctPath = ct.string();
  result.ctSha256 = researchFileSha256(ct);
  result.unitsAssumedMm = options.assumeUnspecifiedMm;
  result.volume.dimensions = series.dimensions;
  result.volume.voxelToPatient = series.voxelToPatient;
  result.volume.ctFile = ct.string();
  result.structures.reserve(names.size());
  for (const auto &name : names) {
    ReferenceStructure structure{name, {}, "ok"};
    const auto path = segmentationDir / (name + ".nii.gz");
    if (!std::filesystem::is_regular_file(path)) structure.status = "not evaluable: missing mask";
    else {
      // loadResearchLabels checks the dimensions and the physical affine.
      const auto labels = loadResearchLabels(series, path, options.assumeUnspecifiedMm);
      for (unsigned i = 0; i < labels.size(); ++i)
        if (labels[i]) structure.sourceIds.push_back(i);
      if (structure.sourceIds.empty()) structure.status = "not evaluable: empty mask";
    }
    result.structures.push_back(std::move(structure));
  }
  for (std::size_t i = 0; i < result.structures.size(); ++i)
    for (std::size_t j = i + 1; j < result.structures.size(); ++j)
      if (const auto n = intersection(result.structures[i].sourceIds, result.structures[j].sourceIds))
        result.overlaps.push_back({result.structures[i].name, result.structures[j].name, n});
  result.volume.density = std::move(series.original);
  if (options.analysisField) { // The original HU move to rawDensity.
    const auto info = applyAnalysisField(result.volume, *options.analysisField, options.assumeUnspecifiedMm);
    result.fieldPath = info.path;
    result.fieldSha256 = info.sha256;
  }
  return result;
}

std::vector<std::string> listReferenceStructures(const std::filesystem::path &segmentationDir) {
  std::vector<std::string> names;
  for (const auto &entry : std::filesystem::directory_iterator(segmentationDir)) {
    const auto file = entry.path().filename().string();
    constexpr std::string_view suffix = ".nii.gz";
    if (entry.is_regular_file() && file.size() > suffix.size() &&
        file.compare(file.size() - suffix.size(), suffix.size(), suffix) == 0)
      names.push_back(file.substr(0, file.size() - suffix.size()));
  }
  std::sort(names.begin(), names.end());
  return names;
}

} // namespace topology
