#include "topology/medical/Volume.hpp"
#include <zlib.h>
#include <glm/gtc/matrix_transform.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <limits>
#include <memory>
#include <set>
#include <stdexcept>

namespace topology {
namespace {
// Adapted from the user's topology-medical-image/src/Nifti.cpp reader.
struct Image {
  glm::ivec3 dimensions{};
  glm::mat4 affine{1};
  std::vector<float> values;
};
void exact(gzFile file, void *output, size_t size) {
  auto *bytes = static_cast<unsigned char *>(output);
  while (size) {
    const int n = gzread(
        file, bytes, static_cast<unsigned>(std::min<size_t>(size, 1 << 20)));
    if (n <= 0)
      throw std::runtime_error("Truncated or corrupt NIfTI data");
    size -= n;
    bytes += n;
  }
}
Image readImage(const std::filesystem::path &path) {
  std::unique_ptr<gzFile_s, decltype(&gzclose)> file(
      gzopen(path.string().c_str(), "rb"), &gzclose);
  if (!file)
    throw std::runtime_error("Cannot open " + path.string());
  std::array<unsigned char, 352> header{};
  exact(file.get(), header.data(), header.size());
  const auto field = [&](auto value, size_t offset) {
    std::memcpy(&value, header.data() + offset, sizeof(value));
    return value;
  };
  if (field(int32_t{}, 0) != 348 ||
      std::memcmp(header.data() + 344, "n+1\0", 4))
    throw std::runtime_error("Expected little-endian single-file NIfTI-1");
  if (field(int16_t{}, 40) != 3)
    throw std::runtime_error("Expected a 3D NIfTI volume");
  Image image;
  size_t count = 1;
  for (int a = 0; a < 3; ++a) {
    const int d = field(int16_t{}, 42 + a * 2);
    if (d < 1 || count > 512000000u / static_cast<unsigned>(d))
      throw std::runtime_error(
          "Invalid or oversized NIfTI volume (limit: 512M voxels)");
    image.dimensions[a] = d;
    count *= d;
  }
  const int type = field(int16_t{}, 70), bits = field(int16_t{}, 72);
  if (!((type == 2 && bits == 8) || (type == 4 && bits == 16) ||
        (type == 512 && bits == 16) || (type == 16 && bits == 32)))
    throw std::runtime_error("Unsupported NIfTI datatype");
  const float offset = field(float{}, 108);
  if (!std::isfinite(offset) || offset < 352 || offset > 1e8f ||
      std::floor(offset) != offset)
    throw std::runtime_error("Invalid NIfTI voxel offset");
  std::array<unsigned char, 4096> scratch{};
  size_t skip = static_cast<size_t>(offset) - header.size();
  while (skip) {
    const auto n = std::min(skip, scratch.size());
    exact(file.get(), scratch.data(), n);
    skip -= n;
  }
  std::vector<unsigned char> raw(count * (bits / 8));
  exact(file.get(), raw.data(), raw.size());
  float slope = field(float{}, 112), intercept = field(float{}, 116);
  if (slope == 0 || !std::isfinite(slope)) {
    slope = 1;
    intercept = 0;
  }
  image.values.resize(count);
  for (size_t i = 0; i < count; ++i) {
    float v = 0;
    if (type == 2)
      v = raw[i];
    else if (type == 4) {
      int16_t x;
      std::memcpy(&x, raw.data() + i * 2, 2);
      v = x;
    } else if (type == 512) {
      uint16_t x;
      std::memcpy(&x, raw.data() + i * 2, 2);
      v = x;
    } else
      std::memcpy(&v, raw.data() + i * 4, 4);
    image.values[i] = v * slope + intercept;
    if (!std::isfinite(image.values[i]))
      throw std::runtime_error("Nonfinite NIfTI scalar");
  }
  if (field(int16_t{}, 254) > 0) {
    for (int row = 0; row < 3; ++row)
      for (int col = 0; col < 4; ++col)
        image.affine[col][row] = field(float{}, 280 + row * 16 + col * 4);
  } else if (field(int16_t{}, 252) > 0) {
    float b = field(float{}, 256), c = field(float{}, 260),
          d = field(float{}, 264);
    const float norm = b * b + c * c + d * d;
    if (norm > 1) {
      const float s = std::sqrt(norm);
      b /= s;
      c /= s;
      d /= s;
    }
    const float a = std::sqrt(std::max(0.f, 1 - b * b - c * c - d * d));
    glm::mat3 rotation;
    rotation[0] = {a * a + b * b - c * c - d * d, 2 * (b * c + a * d),
                   2 * (b * d - a * c)};
    rotation[1] = {2 * (b * c - a * d), a * a + c * c - b * b - d * d,
                   2 * (c * d + a * b)};
    rotation[2] = {2 * (b * d + a * c), 2 * (c * d - a * b),
                   a * a + d * d - c * c - b * b};
    for (int i = 0; i < 3; ++i) {
      float spacing = field(float{}, 80 + 4 * i);
      if (i == 2 && field(float{}, 76) < 0)
        spacing = -spacing;
      image.affine[i] = glm::vec4(rotation[i] * spacing, 0);
      image.affine[3][i] = field(float{}, 268 + 4 * i);
    }
  } else {
    for (int a = 0; a < 3; ++a)
      image.affine[a][a] = field(float{}, 80 + a * 4);
  }
  // NIfTI spatial units: normalize the affine to millimetres.
  const unsigned units = header[123] & 7;
  const float mm = units == 1 ? 1000.f : (units == 3 ? 0.001f : 1.f);
  if (units != 1 && units != 2 && units != 3)
    throw std::runtime_error(
        "NIfTI spatial units must be metres, millimetres or microns");
  for (int c = 0; c < 4; ++c)
    for (int r = 0; r < 3; ++r) {
      image.affine[c][r] *= mm;
      if (!std::isfinite(image.affine[c][r]))
        throw std::runtime_error("Invalid NIfTI affine");
    }
  const float determinant = glm::determinant(image.affine);
  if (!std::isfinite(determinant) || std::abs(determinant) < 1e-10f)
    throw std::runtime_error("Singular NIfTI affine");
  return image;
}
} // namespace

namespace {
std::filesystem::path imagePath(const std::filesystem::path &stem) {
  for (const auto *suffix : {".nii", ".nii.gz"}) {
    const auto path = std::filesystem::path(stem.string() + suffix);
    if (std::filesystem::is_regular_file(path)) return path;
  }
  return {};
}
struct CaseFiles { std::filesystem::path ct, labels; bool list; };
CaseFiles caseFiles(const std::filesystem::path &root, int number) {
  const auto id = std::to_string(number);
  std::filesystem::path unannotated;
  for (const auto &ctDirectory : {root / "volume", root}) {
    const auto ct = imagePath(ctDirectory / ("volume-" + id));
    if (ct.empty()) continue;
    if (unannotated.empty()) unannotated = ct;
    auto labels = imagePath((ctDirectory == root ? root : root / "segmentations") / ("segmentation-" + id));
    if (!labels.empty()) return {ct, labels, true};
    if (ctDirectory == root) {
      labels = imagePath(root / ("labels-" + id));
      if (!labels.empty()) return {ct, labels, false};
    }
  }
  if (!unannotated.empty()) return {unannotated, {}, false};
  throw std::runtime_error("No CT for case " + id + " in " + root.string());
}
} // namespace
std::vector<int> availableMedicalCases(const std::string &directory) {
  const auto root = std::filesystem::path(directory);
  std::set<int> cases;
  for (const auto &folder : {root / "volume", root}) {
    if (!std::filesystem::is_directory(folder)) continue;
    for (const auto &entry : std::filesystem::directory_iterator(folder)) {
      auto name = entry.path().filename().string();
      if (name.rfind("volume-", 0) != 0) continue;
      const auto end = name.find(".nii", 7);
      if (end == std::string::npos || (name.substr(end) != ".nii" && name.substr(end) != ".nii.gz")) continue;
      const auto text = name.substr(7, end - 7);
      if (text.empty() || text.find_first_not_of("0123456789") != std::string::npos) continue;
      try {
        const int id = std::stoi(text);
        caseFiles(root, id);
        cases.insert(id);
      } catch (const std::exception &) { /* Ignore unavailable/unrepresentable cases. */ }
    }
  }
  return {cases.begin(), cases.end()};
}
MedicalVolume loadMedicalVolume(const std::string &directory, int number) {
  const auto root = std::filesystem::absolute(directory);
  if (number < 0) {
    const auto cases = availableMedicalCases(directory);
    if (cases.empty()) throw std::runtime_error("No CT cases in " + directory);
    number = std::find(cases.begin(), cases.end(), 8) != cases.end() ? 8 : cases.front();
  }
  const auto files = caseFiles(root, number);
  const bool list = files.list;
  auto ct = readImage(files.ct);
  MedicalVolume volume;
  volume.caseNumber = number;
  volume.ctFile = files.ct.string();
  volume.labelsFile = files.labels.string();
  volume.listSegmentation = list;
  volume.dimensions = ct.dimensions;
  volume.voxelToPatient = ct.affine;
  volume.density = std::move(ct.values);
  if (files.labels.empty()) return volume;

  auto labels = readImage(files.labels);
  if (volume.dimensions != labels.dimensions)
    throw std::runtime_error("CT / label dimensions differ");
  for (int c = 0; c < 4; ++c)
    for (int r = 0; r < 4; ++r)
      if (std::abs(volume.voxelToPatient[c][r] - labels.affine[c][r]) > 0.001f)
        throw std::runtime_error("CT / label affines differ");
  volume.labels.reserve(labels.values.size());
  std::array<bool, 7> present{};
  for (float v : labels.values) {
    const int maxLabel = list ? 2 : 6;
    if (v < -0.001f || v > maxLabel + 0.001f)
      throw std::runtime_error(list ? "Label value outside LiST range" : "Label value outside CT-ORG range");
    const int label = static_cast<int>(std::round(v));
    if (label < 0 || label > 6 || std::abs(v - label) > 0.001f)
      throw std::runtime_error("Invalid CT-ORG label after NIfTI scaling");
    volume.labels.push_back(static_cast<uint8_t>(label));
    present[label] = true;
  }
  for (int i = 1; i < 7; ++i)
    if (present[i])
      volume.organs.push_back(i);
  return volume;
}

glm::ivec3 OrganVolume::coordinates(unsigned id) const {
  return {id % dimensions.x, (id / dimensions.x) % dimensions.y,
          id / (dimensions.x * dimensions.y)};
}
unsigned OrganVolume::index(glm::ivec3 p) const {
  return (p.z * dimensions.y + p.y) * dimensions.x + p.x;
}
void OrganVolume::setField(ScalarField field) {
  scalar.resize(density.size());
  minimum = std::numeric_limits<float>::infinity();
  maximum = -minimum;
  for (unsigned i = 0; i < density.size(); ++i) {
    scalar[i] =
        field == ScalarField::Hounsfield
            ? density[i]
            : (voxelToPatient * glm::vec4(glm::vec3(coordinates(i)), 1)).z;
    if (mask[i]) {
      minimum = std::min(minimum, scalar[i]);
      maximum = std::max(maximum, scalar[i]);
    }
  }
}
OrganVolume cropOrgan(const MedicalVolume &volume, int label,
                       ScalarField field, int contextLabel) {
  const auto dims = volume.dimensions;
  glm::ivec3 low = dims, high(-1);
  for (unsigned i = 0; i < volume.labels.size(); ++i)
    if (volume.labels[i] == label || (contextLabel > 0 && volume.labels[i] == contextLabel)) {
      const glm::ivec3 p(i % dims.x, (i / dims.x) % dims.y,
                         i / (dims.x * dims.y));
      low = glm::min(low, p);
      high = glm::max(high, p);
    }
  if (high.x < 0 || label == 0)
    throw std::runtime_error("Requested organ is absent");
  low = glm::max(low - 1, glm::ivec3(0));
  high = glm::min(high + 1, dims - 1);
  OrganVolume organ;
  organ.label = label;
  organ.offset = low;
  organ.dimensions = high - low + 1;
  organ.voxelToPatient =
      volume.voxelToPatient * glm::translate(glm::mat4(1), glm::vec3(low));
  const unsigned size =
      organ.dimensions.x * organ.dimensions.y * organ.dimensions.z;
  organ.density.resize(size);
  organ.mask.resize(size);
  if (contextLabel > 0) organ.contextMask.resize(size);
  organ.sourceIds.resize(size);
  for (unsigned i = 0; i < size; ++i) {
    const auto p = organ.coordinates(i) + low;
    const unsigned src = (p.z * dims.y + p.y) * dims.x + p.x;
    organ.sourceIds[i] = src;
    organ.density[i] = volume.density[src];
    organ.mask[i] = volume.labels[src] == label;
    if (contextLabel > 0) organ.contextMask[i] = volume.labels[src] == contextLabel;
    organ.count += organ.mask[i];
  }
  if (!organ.count)
    throw std::runtime_error("Requested organ is absent");
  organ.setField(field);
  return organ;
}
const char *organName(int label) {
  static const char *names[] = {"Background", "Liver", "Bladder", "Lungs",
                                "Kidneys",    "Bone",  "Brain"};
  return label >= 0 && label <= 6 ? names[label] : "Unknown";
}
const char *organName(const MedicalVolume &volume, int label) {
  if (volume.listSegmentation) {
    static const char *names[] = {"Background", "Liver", "Tumor"};
    return label >= 0 && label <= 2 ? names[label] : "Unknown";
  }
  return organName(label);
}
} // namespace topology
