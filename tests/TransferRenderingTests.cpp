#include "topology/graphics/VolumeRenderer.hpp"
#include "topology/graphics/Window.hpp"
#include <fstream>
#include <iostream>
#include <stdexcept>

using namespace topology;
namespace {
constexpr int imageSize = 256;
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
std::vector<glm::vec3> image(VolumeRenderer &renderer, const Camera &camera,
                             const VolumeRenderSettings &settings,
                             int slice = -1) {
  renderer.draw({0, 0, imageSize, imageSize}, camera, 40, 400, 0.35f, 40, 1,
                false, slice, false, settings);
  std::vector<glm::vec3> pixels(imageSize * imageSize);
  glReadPixels(0, 0, imageSize, imageSize, GL_RGB, GL_FLOAT, pixels.data());
  require(glGetError() == GL_NO_ERROR, "OpenGL quality rendering error");
  return pixels;
}
float difference(const std::vector<glm::vec3> &a,
                 const std::vector<glm::vec3> &b) {
  float sum = 0;
  for (std::size_t i = 0; i < a.size(); ++i)
    sum += glm::length(a[i] - b[i]);
  return sum / a.size();
}
void saveImage(const std::string &path, const std::vector<glm::vec3> &pixels) {
  std::ofstream file(path, std::ios::binary);
  file << "P6\n" << imageSize << ' ' << imageSize << "\n255\n";
  for (int y = imageSize - 1; y >= 0; --y)
    for (int x = 0; x < imageSize; ++x)
      for (int c = 0; c < 3; ++c)
        file.put(static_cast<unsigned char>(
            glm::clamp(pixels[y * imageSize + x][c], 0.f, 1.f) * 255));
  require(file.good(), "Cannot write comparison image");
}
void qualityTests(VolumeRenderer &renderer) {
  OrganVolume volume;
  volume.dimensions = {16, 16, 12};
  volume.voxelToPatient[0][0] = volume.voxelToPatient[1][1] = 0.7f;
  volume.voxelToPatient[2][2] = 5;
  volume.density.assign(16 * 16 * 12, 40);
  volume.scalar = volume.density;
  volume.mask.assign(volume.density.size(), 1);
  Camera camera;
  camera.pitch = 1.1f;
  camera.distance = 3;
  TransferFunction tf;
  for (auto &point : tf.points)
    point = {0.8f, 0.7f, 0.6f, 0.08f};
  renderer.transferFunction(tf);
  renderer.upload(volume);
  VolumeRenderSettings plain{false, false, false, 0.5f};
  const auto uniform = image(renderer, camera, plain);
  auto varied = plain;
  varied.jitter = true;
  require(difference(uniform, image(renderer, camera, varied)) < 0.001f,
          "Jitter must preserve homogeneous path opacity, including final "
          "segments");
  varied.stepVoxels = 0.25f;
  require(difference(uniform, image(renderer, camera, varied)) < 0.001f,
          "Physical opacity must be stable under finer anisotropic sampling");
  for (unsigned i = 0; i < volume.mask.size(); ++i) {
    const auto p =
        (glm::vec3(volume.coordinates(i)) - glm::vec3(7.5f, 7.5f, 5.5f)) /
        glm::vec3(6, 6, 4);
    volume.mask[i] = glm::dot(p, p) < 1;
    volume.density[i] = 40 + 100 * p.x;
  }
  volume.scalar = volume.density;
  const auto originalMask = volume.mask;
  const auto originalDensity = volume.density;
  renderer.upload(volume);
  const auto hard = image(renderer, camera, plain);
  varied = plain;
  varied.smoothMask = true;
  const auto smooth = image(renderer, camera, varied);
  require(difference(hard, smooth) > 0.001f,
          "Coverage control must soften boundaries");
  varied.shading = true;
  require(
      difference(smooth, image(renderer, camera, varied)) > 0.001f,
      "Physical gradient lighting must change nonuniform volume appearance");
  varied.shading = false;
  varied.jitter = true;
  const auto jittered = image(renderer, camera, varied);
  require(difference(smooth, jittered) > 0.00001f,
          "Jitter must vary ray phases");
  require(difference(jittered, image(renderer, camera, varied)) == 0,
          "Stationary jitter must be deterministic");
  require(difference(image(renderer, camera, plain, 6),
                     image(renderer, camera, VolumeRenderSettings{}, 6)) == 0,
          "Quality controls must not change native CT slice");
  require(volume.mask == originalMask && volume.density == originalDensity,
          "Quality rendering must not mutate native data");
}
} // namespace

int main(int argc, char **argv) {
  Window window(true);
  VolumeRenderer renderer;
  OrganVolume volume;
  volume.dimensions = {8, 8, 8};
  volume.density.assign(512, 40);
  volume.scalar.assign(512, 40);
  volume.mask.assign(512, 1);
  renderer.upload(volume);
  Camera camera;
  camera.yaw = camera.pitch = 0;
  const auto pixel = [&](float opacity, bool band = false, int slice = -1) {
    renderer.draw({0, 0, 64, 64}, camera, 40, 400, opacity, 40, 1, band, slice);
    glm::vec3 rgb;
    glReadPixels(32, 32, 1, 1, GL_RGB, GL_FLOAT, &rgb.x);
    require(glGetError() == GL_NO_ERROR, "OpenGL transfer rendering error");
    return rgb;
  };
  const auto background = pixel(0);
  const auto originalSlice = pixel(1, false, 4);
  TransferFunction tf;
  for (auto &point : tf.points)
    point = {1, 0, 0, 0.2f};
  renderer.transferFunction(tf);
  const auto red = pixel(1);
  require(red.r > background.r + 0.3f && red.g < background.g,
          "GPU uses uploaded RGB/extinction LUT");
  const auto slice = pixel(1, false, 4);
  require(glm::length(slice - originalSlice) < 0.01f,
          "CT slice does not use DVR LUT");
  for (auto &point : tf.points)
    point.a = 0;
  renderer.transferFunction(tf);
  require(glm::length(pixel(1) - background) < 0.01f,
          "Zero extinction is transparent");
  const auto band = pixel(1, true);
  require(band.r > background.r + 0.3f && band.g > background.g + 0.2f,
          "Band reveals transparent HU");
  require(glm::length(pixel(0, true) - background) < 0.01f,
          "Band obeys global opacity zero");
  std::vector<unsigned> members;
  for (unsigned i = 0; i < 512; ++i)
    members.push_back(i);
  renderer.select(volume, &members);
  require(pixel(1).r > background.r + 0.3f, "ROI reveals transparent HU");
  require(glm::length(pixel(0) - background) < 0.01f,
          "ROI obeys global opacity zero");
  qualityTests(renderer);
  // Optional same-data comparison, without graph computation or UI changes.
  if (argc == 3) {
    const auto source = loadMedicalVolume(argv[1]);
    renderer.upload(cropOrgan(source, 5, ScalarField::Hounsfield));
    renderer.transferFunction(TransferFunction{});
    camera = Camera{};
    camera.distance = 5;
    saveImage(std::string(argv[2]) + "-unlit-hard.ppm",
              image(renderer, camera, {false, false, false, 0.5f}));
    saveImage(std::string(argv[2]) + "-quality.ppm",
              image(renderer, camera, {}));
  }
  std::cout << "GPU transfer rendering invariants passed\n";
}
