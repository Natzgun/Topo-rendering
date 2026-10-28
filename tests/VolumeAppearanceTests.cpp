#include "VolumeAppearanceTests.hpp"
#include "topology/graphics/VolumeRenderer.hpp"
#include <fstream>
#include <numeric>
#include <stdexcept>

namespace topology::tests {
namespace {
constexpr int imageSize = 512;
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
std::vector<glm::vec3> render(VolumeRenderer &renderer,
                             const VolumeRenderSettings &settings,
                             int slice = -1) {
  Camera camera;
  camera.yaw = camera.pitch = 0;
  camera.distance = 5;
  renderer.draw({0, 0, imageSize, imageSize}, camera, 40, 400, 1, 40, 1,
                false, slice, false, settings);
  std::vector<glm::vec3> pixels(imageSize * imageSize);
  glReadPixels(0, 0, imageSize, imageSize, GL_RGB, GL_FLOAT, pixels.data());
  require(glGetError() == GL_NO_ERROR, "OpenGL boundary rendering error");
  return pixels;
}
void save(const std::string &path, const std::vector<glm::vec3> &pixels) {
  std::ofstream file(path, std::ios::binary);
  file << "P6\n" << imageSize << ' ' << imageSize << "\n255\n";
  for (int y = imageSize - 1; y >= 0; --y)
    for (int x = 0; x < imageSize; ++x)
      for (int c = 0; c < 3; ++c)
        file.put(static_cast<unsigned char>(
            glm::clamp(pixels[y * imageSize + x][c], 0.f, 1.f) * 255));
  require(file.good(), "Cannot write boundary comparison");
}
} // namespace

void boundaryTests(VolumeRenderer &renderer) {
  OrganVolume volume;
  volume.dimensions = {5, 5, 5};
  volume.density.assign(125, 40);
  volume.mask.resize(125);
  volume.sourceIds.resize(125);
  std::iota(volume.sourceIds.begin(), volume.sourceIds.end(), 0);
  for (unsigned i = 0; i < volume.mask.size(); ++i) {
    const auto p = volume.coordinates(i);
    volume.mask[i] = p.x > 0 && p.x < 4 && p.y > 0 && p.y < 4 &&
                     p.z > 0 && p.z < 4;
    volume.count += volume.mask[i];
  }
  volume.setField(ScalarField::Hounsfield);
  const auto originalMask = volume.mask;
  const auto originalHU = volume.density;
  const auto segmentation =
      volumeContourSegmentation(volume, ScalarField::Hounsfield, true);
  const ContourBranches branches(segmentation.graph);
  renderer.upload(volume);
  renderer.topology(segmentation, branches);
  TransferFunction transfer;
  for (auto &point : transfer.points)
    point = {1, 1, 1, .4f};
  renderer.transferFunction(transfer);
  VolumeRenderSettings hard{false, false, false, .25f};
  auto soft = hard;
  soft.smoothMask = true;
  const auto hardPixels = render(renderer, hard);
  const auto softPixels = render(renderer, soft);
  const auto center = (imageSize / 2) * imageSize + imageSize / 2;
  require(softPixels[center].r < hardPixels[center].r - .01f,
          "PL boundary smoothing must attenuate boundary extinction");
  require(render(renderer, hard) == hardPixels,
          "Disabling boundary smoothing must restore the original DVR");
  require(render(renderer, hard, 2) == render(renderer, soft, 2),
          "PL boundary smoothing must not change the native CT slice");
  soft.smoothNormals = true;
  require(render(renderer, soft) == softPixels,
          "Filtered lighting fields must not change unlit optical material");
  auto lit = soft;
  lit.shading = true;
  const auto filteredNormals = render(renderer, lit);
  lit.smoothNormals = false;
  const auto originalNormals = render(renderer, lit);
  float difference = 0;
  for (size_t i = 0; i < filteredNormals.size(); ++i)
    difference += glm::length(filteredNormals[i] - originalNormals[i]);
  require(difference / filteredNormals.size() > .0001f,
          "Gaussian lighting normals must affect PL shading, not only legacy DVR");
  // Exact PL ownership is queried independently of the optical boundary fade.
  for (glm::vec3 p : {glm::vec3(2), glm::vec3(.51f, 2, 2),
                      glm::vec3(.49f, 2, 2)}) {
    const auto cpu = segmentation.sample(p);
    const int expected = cpu.region.kind == ContourRegion::Kind::Outside
                             ? -1 : int(branches.owner(cpu.region));
    require(int(renderer.classify(p).x) == expected,
            "Optical feathering must not alter PL ownership or extend its domain");
  }
  require(volume.mask == originalMask && volume.density == originalHU,
          "Boundary smoothing must preserve source CT and labels");
}

void compareAppearance(VolumeRenderer &renderer, const std::string &directory,
                       const std::string &prefix, int label) {
  const auto source = loadMedicalVolume(directory);
  const auto volume = cropOrgan(source, label, ScalarField::Hounsfield);
  const auto segmentation =
      volumeContourSegmentation(volume, ScalarField::Hounsfield, true);
  const ContourBranches branches(segmentation.graph);
  renderer.upload(volume);
  renderer.topology(segmentation, branches);
  renderer.transferFunction(TransferFunction::softTissue());
  auto settings = VolumeRenderSettings::anatomical();
  settings.smoothMask = false;
  save(prefix + "-pl-hard.ppm", render(renderer, settings));
  settings.smoothMask = true;
  save(prefix + "-pl-soft.ppm", render(renderer, settings));
  settings.smoothNormals = false;
  save(prefix + "-pl-faceted.ppm", render(renderer, settings));
}
} // namespace topology::tests
