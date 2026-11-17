#include "VolumePerformance.hpp"
#include "topology/graphics/VolumeRenderer.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace topology::tests {
void benchmarkVolume(VolumeRenderer &renderer, const std::string &directory,
                     int label) {
  const auto source = loadMedicalVolume(directory);
  const auto volume = cropOrgan(source, label, ScalarField::Hounsfield);
  MedicalVolume native;
  native.dimensions = volume.dimensions;
  native.density = volume.density;
  native.voxelToPatient = volume.voxelToPatient;
  const auto tree = trilinearProductionTree(native);
  const TrilinearExploration exploration(tree, native);
  const BranchTransfer transfer(exploration.hierarchy);
  const auto uploadStart = std::chrono::steady_clock::now();
  renderer.upload(volume);
  renderer.topology(tree, exploration, transfer);
  renderer.transferFunction(TransferFunction::softTissue());
  glFinish();
  const auto uploadMs = std::chrono::duration<double, std::milli>(
      std::chrono::steady_clock::now() - uploadStart).count();
  std::cout << "GPU: " << glGetString(GL_RENDERER) << "\nCT " << organName(label)
            << " / " << volume.dimensions.x << 'x' << volume.dimensions.y << 'x'
            << volume.dimensions.z << " / " << exploration.hierarchy.branches.size()
            << " branches / upload " << uploadMs << " ms\n"
            << "730x327 viewport; rotating camera; 3 warm-up + 7 timed frames; "
               "draw+glFinish only (not complete viewer FPS)\n";
  auto local = VolumeRenderSettings::anatomical();
  local.stepVoxels = .5f;
  local.shadows = local.ambientOcclusion = false;
  const auto measure = [&](const char *name, bool topology,
                           const VolumeRenderSettings &settings) {
    renderer.topologyEnabled(topology);
    Camera camera;
    camera.distance = 5;
    std::array<double, 7> samples;
    for (int i = -3; i < int(samples.size()); ++i) {
      camera.yaw = .4f + .01f * i;
      glFinish();
      const auto start = std::chrono::steady_clock::now();
      renderer.draw({0, 0, 730, 327}, camera, 40, 400, 1, 40, 1,
                    false, -1, false, settings);
      glFinish();
      if (i >= 0)
        samples[i] = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - start).count();
    }
    if (glGetError() != GL_NO_ERROR)
      throw std::runtime_error("OpenGL volume benchmark error");
    std::sort(samples.begin(), samples.end());
    const auto median = samples[samples.size() / 2];
    std::cout << std::fixed << std::setprecision(2) << name << ": " << median
              << " ms median (" << 1000 / median << " draws/s), "
              << samples.back() << " ms max\n";
  };
  measure("Global/local lighting, step .5", false, local);
  measure("Trilinear/local lighting, step .5", true, local);
  auto detailed = local;
  detailed.stepVoxels = .25f;
  detailed.shadows = true;
  measure("Trilinear/shadows, step .25", true, detailed);
  detailed.shadows = false;
  detailed.ambientOcclusion = true;
  measure("Trilinear/AO, step .25", true, detailed);
  detailed.shadows = true;
  measure("Trilinear/shadows+AO, step .25", true, detailed);
  measure("Trilinear/interactive preview, step 1", true, detailed.forInteraction());
}
} // namespace topology::tests
