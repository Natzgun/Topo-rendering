#include "topology/medical/Volume.hpp"
#include <glm/gtc/matrix_transform.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace topology {
void applyLocalContrast(OrganVolume &crop, const MedicalVolume &source, const VolumeBox &box);
namespace {
void validate(const MedicalVolume &v) {
  std::size_t count = 1;
  for (int a = 0; a < 3; ++a) {
    if (v.dimensions[a] < 2 ||
        count > std::numeric_limits<std::size_t>::max() / std::size_t(v.dimensions[a]))
      throw std::invalid_argument("CT box requires at least two samples per axis");
    count *= v.dimensions[a];
  }
  if (v.density.size() != count || (!v.labels.empty() && v.labels.size() != count))
    throw std::invalid_argument("CT box arrays do not match dimensions");
  for (int c = 0; c < 4; ++c)
    for (int r = 0; r < 4; ++r)
      if (!std::isfinite(v.voxelToPatient[c][r]))
        throw std::invalid_argument("CT box requires a finite affine");
  if (v.voxelToPatient[0][3] != 0 || v.voxelToPatient[1][3] != 0 ||
      v.voxelToPatient[2][3] != 0 || v.voxelToPatient[3][3] != 1 ||
      glm::determinant(glm::dmat3(v.voxelToPatient)) == 0)
    throw std::invalid_argument("CT box requires a nonsingular patient affine");
}
} // namespace

VolumeBox organVolumeBox(const MedicalVolume &v, int label, float marginMm,
                         bool includeRelatedLabels) {
  validate(v);
  if (!std::isfinite(marginMm) || marginMm < 0 || label <= 0 || label > 255 || v.labels.empty())
    throw std::invalid_argument("Organ ROI requires labels and a finite nonnegative margin");
  VolumeBox box{v.dimensions, glm::ivec3(0)};
  bool present = false;
  // LiST separates tumor from liver. Either selection must enclose both, even
  // when a tumor label extends slightly beyond the liver segmentation.
  const bool liverTumor = includeRelatedLabels && v.listSegmentation && (label == 1 || label == 2);
  for (std::size_t i = 0; i < v.labels.size(); ++i) {
    present |= v.labels[i] == label;
    if (v.labels[i] != label && !(liverTumor && (v.labels[i] == 1 || v.labels[i] == 2))) continue;
    const glm::ivec3 p(i % v.dimensions.x, (i / v.dimensions.x) % v.dimensions.y,
                       i / (std::size_t(v.dimensions.x) * v.dimensions.y));
    box.low = glm::min(box.low, p);
    box.high = glm::max(box.high, p + 1);
  }
  if (!present) throw std::invalid_argument("Requested ROI organ is absent");
  const auto inverse = glm::inverse(glm::dmat3(v.voxelToPatient));
  for (int a = 0; a < 3; ++a) {
    // Row norms map a physical-radius ball to conservative index padding,
    // including reflected, rotated and sheared acquisitions.
    const double radius = marginMm * glm::length(glm::dvec3(inverse[0][a], inverse[1][a], inverse[2][a]));
    const int padding = int(std::min(double(v.dimensions[a]), std::ceil(radius)));
    box.low[a] = std::max(0, box.low[a] - padding);
    box.high[a] += std::min(padding, v.dimensions[a] - box.high[a]);
    if (box.high[a] - box.low[a] < 2) {
      box.low[a] = std::max(0, box.low[a] - 1);
      box.high[a] = std::min(v.dimensions[a], box.low[a] + 2);
    }
  }
  return box;
}

MedicalVolume cropMedicalVolume(const MedicalVolume &v, const VolumeBox &box) {
  validate(v);
  for (int a = 0; a < 3; ++a)
    if (box.low[a] < 0 || box.low[a] > v.dimensions[a] - 2 ||
        box.high[a] > v.dimensions[a] || box.high[a] < box.low[a] + 2)
      throw std::invalid_argument("ROI bounds must lie inside CT with at least two samples per axis");
  MedicalVolume result;
  result.dimensions = box.high - box.low;
  result.voxelToPatient = v.voxelToPatient * glm::translate(glm::mat4(1), glm::vec3(box.low));
  result.listSegmentation = v.listSegmentation;
  result.analysisField = v.analysisField;
  if (!v.rawDensity.empty()) result.rawDensity.reserve(std::size_t(result.dimensions.x) * result.dimensions.y * result.dimensions.z);
  const auto d = result.dimensions;
  const std::size_t count = std::size_t(d.x) * d.y * d.z;
  result.density.reserve(count);
  if (!v.labels.empty()) result.labels.reserve(count);
  std::array<bool, 256> present{};
  for (int z = box.low.z; z < box.high.z; ++z)
    for (int y = box.low.y; y < box.high.y; ++y) {
      const auto begin = (std::size_t(z) * v.dimensions.y + y) * v.dimensions.x + box.low.x;
      result.density.insert(result.density.end(), v.density.begin() + begin, v.density.begin() + begin + d.x);
      if (!v.rawDensity.empty())
        result.rawDensity.insert(result.rawDensity.end(), v.rawDensity.begin() + begin, v.rawDensity.begin() + begin + d.x);
      if (!v.labels.empty()) {
        result.labels.insert(result.labels.end(), v.labels.begin() + begin, v.labels.begin() + begin + d.x);
        for (int x = 0; x < d.x; ++x) present[v.labels[begin + x]] = true;
      }
    }
  for (int label = 1; label < 256; ++label) if (present[label]) result.organs.push_back(label);
  return result;
}
OrganVolume cropRectangularVolume(const MedicalVolume &volume, const VolumeBox &box,
                                  ScalarField field) {
  if (volume.density.size() > std::numeric_limits<unsigned>::max())
    throw std::length_error("Rectangular CT source exceeds native voxel IDs");
  auto cropped = cropMedicalVolume(volume, box);
  OrganVolume result;
  result.dimensions = cropped.dimensions;
  result.offset = box.low;
  result.voxelToPatient = cropped.voxelToPatient;
  result.density = std::move(cropped.density);
  result.renderDensity = std::move(cropped.rawDensity); // Original HU when density is an analysis field.
  result.count = static_cast<unsigned>(result.density.size());
  result.mask.assign(result.count, 1);
  result.sourceIds.resize(result.count);
  for (unsigned i = 0; i < result.count; ++i) {
    const auto p = result.coordinates(i) + box.low;
    result.sourceIds[i] = (std::size_t(p.z) * volume.dimensions.y + p.y) * volume.dimensions.x + p.x;
  }
  if (field == ScalarField::LocalContrast) applyLocalContrast(result, volume, box);
  else result.setField(field);
  return result;
}
} // namespace topology
