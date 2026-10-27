#include "topology/graphics/VolumeRenderer.hpp"
#include "topology/graphics/Window.hpp"
#include <iostream>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
} // namespace

int main() {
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
  std::cout << "GPU transfer rendering invariants passed\n";
}
