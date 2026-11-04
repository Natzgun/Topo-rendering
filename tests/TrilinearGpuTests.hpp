#pragma once
#include "topology/graphics/VolumeRenderer.hpp"
#include <iostream>
#include <stdexcept>
#include <random>

namespace topology::tests {
inline OrganVolume nativeDisplay(const MedicalVolume &source) {
  OrganVolume display;
  display.dimensions = source.dimensions;
  display.voxelToPatient = source.voxelToPatient;
  display.density = source.density;
  display.mask.assign(source.density.size(), 1);
  display.count = source.density.size();
  return display;
}
inline void nativeBranchLookupTests(VolumeRenderer &renderer) {
  const auto require = [](bool condition, const char *message) {
    if (!condition) throw std::runtime_error(message);
  };
  std::mt19937 random(2007);
  unsigned certified = 0, doubtful = 0;
  for (unsigned fixture = 0; fixture < 6; ++fixture) {
    MedicalVolume source;
    source.dimensions = {3, 3, 3};
    // Repeated levels exercise saddle/node ownership, not just regular arcs.
    for (unsigned i = 0; i < 27; ++i) source.density.push_back(float(int(random() % 9) - 4));
    const auto original = source.density;
    const auto tree = trilinearProductionTree(source);
    const TrilinearExploration exploration(tree, source);
    BranchTransfer transfer(exploration.hierarchy);
    renderer.upload(nativeDisplay(source));
    renderer.topology(tree, exploration, transfer);
    for (int z = 0; z <= 4; ++z) for (int y = 0; y <= 4; ++y) for (int x = 0; x <= 4; ++x) {
      const glm::vec3 p = glm::vec3(x, y, z) * .5f;
      const auto exact = trilinearProductionSample(tree, glm::dvec3(p));
      const float owner = float(exploration.hierarchy.owner(exact.region));
      const auto gpu = renderer.classifyGpu(p);
      if (gpu.x == -2) {
        ++doubtful;
        require(renderer.classify(p).x == owner, "Doubtful branch walk lost exact CPU fallback");
      } else {
        ++certified;
        require(gpu.x == owner, "Certified branch walk disagrees with exact node/arc ownership");
      }
    }
    Camera camera;
    VolumeRenderSettings plain{false, false, false, .5f};
    for (unsigned b = 0; b < exploration.hierarchy.branches.size(); ++b) {
      renderer.selectBranch(int(b));
      renderer.draw({0, 0, 32, 32}, camera, 0, 8, 1, 0, 0, false, -1, false, plain);
      glFinish();
      require(glGetError() == GL_NO_ERROR, "Selected-branch DVR failed on a multi-saddle hierarchy");
    }
    require(source.density == original, "Branch lookup changed native HU");
    renderer.upload(nativeDisplay(source)); // Release borrowed tree before fixture destruction.
  }
  require(certified > 200, "Branch lookup parity test certified too few samples");
  std::cout << "Native branch lookup: " << certified << " exact agreements, " << doubtful
            << " explicit uncertainties; every fixture branch selected and rendered\n";
}
inline void nativeTrilinearGpuTests(VolumeRenderer &renderer) {
  const auto require = [](bool condition, const char *message) {
    if (!condition) throw std::runtime_error(message);
  };
  MedicalVolume source;
  source.dimensions = {5, 3, 3};
  for (int z = 0; z < 3; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 5; ++x)
    source.density.push_back(float(x + 2*y + 4*z));
  const auto original = source.density;
  const auto tree = trilinearProductionTree(source);
  const TrilinearExploration exploration(tree, source);
  BranchTransfer transfer(exploration.hierarchy);
  const auto display = nativeDisplay(source);
  renderer.upload(display);
  renderer.topology(tree, exploration, transfer);
  unsigned certified = 0, unresolved = 0;
  for (int z = 0; z < 6; ++z) for (int y = 0; y < 6; ++y) for (int x = 0; x < 8; ++x) {
    const glm::vec3 position((x + .173f)*4/8, (y + .271f)*2/6, (z + .389f)*2/6);
    const auto cpu = trilinearProductionSample(tree, glm::dvec3(position));
    const float owner = float(exploration.hierarchy.owner(cpu.region));
    const auto gpu = renderer.classifyGpu(position);
    if (gpu.x == -2) ++unresolved;
    else {
      ++certified;
      require(gpu.x == owner && std::abs(gpu.y - cpu.value.convert_to<float>()) < .00002f,
              "Certified native GPU branch/HU disagrees with exact CPU classification");
    }
    require(renderer.classify(position).x == owner, "Native GPU/CPU query fallback changed contour owner");
  }
  require(certified > 250, "Native regular-sample GPU classifier is vacuously unresolved");
  for (int z = 0; z < 3; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 5; ++x) {
    const glm::vec3 p(x, y, z);
    const auto cpu = trilinearProductionSample(tree, glm::dvec3(p));
    require(renderer.classifyGpu(p).x == float(exploration.hierarchy.owner(cpu.region)),
            "Native boundary/vertex GPU owner differs from exact ownership");
  }
  require(renderer.classifyGpu({-.01f, 1, 1}).x == -1 &&
              renderer.classifyGpu({4.01f, 1, 1}).x == -1,
          "Native GPU classifier extrapolated into a half-voxel PL extension");

  MedicalVolume peaks;
  peaks.dimensions = {5, 3, 3};
  for (int z = 0; z < 3; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 5; ++x)
    peaks.density.push_back((x == 1 || x == 3) && y == 1 && z == 1 ? 100 : 0);
  const auto peaksTree = trilinearProductionTree(peaks);
  const TrilinearExploration peaksExploration(peaksTree, peaks);
  BranchTransfer peaksTransfer(peaksExploration.hierarchy);
  renderer.upload(nativeDisplay(peaks));
  renderer.topology(peaksTree, peaksExploration, peaksTransfer);
  unsigned peakCertified = 0;
  for (int z = 0; z < 4; ++z) for (int y = 0; y < 4; ++y) for (int x = 0; x < 8; ++x) {
    const glm::vec3 p((x + .137f)*.5f, (y + .271f)*.5f, (z + .389f)*.5f);
    const auto cpu = trilinearProductionSample(peaksTree, glm::dvec3(p));
    const auto gpu = renderer.classifyGpu(p);
    if (gpu.x != -2) {
      ++peakCertified;
      require(gpu.x == float(peaksExploration.hierarchy.owner(cpu.region)),
              "Native GPU confused disconnected equal-height peak branches");
    }
  }
  require(peakCertified > 100, "Two-peak GPU classifier did not certify enough regular samples");
  const glm::vec3 editedPosition(.75f, .8f, .7f);
  const auto editedSample = trilinearProductionSample(peaksTree, glm::dvec3(editedPosition));
  const unsigned child = peaksExploration.hierarchy.owner(editedSample.region);
  const int parent = peaksExploration.hierarchy.branches[child].parent;
  require(parent >= 0, "Branch TF fixture lost its child/ancestor hierarchy");
  TransferFunction inherited;
  for (auto &point : inherited.points) point = {0, 1, 0, .25f};
  peaksTransfer.overrides[parent] = inherited;
  renderer.branchTransfer(peaksExploration, peaksTransfer);
  require(glm::length(renderer.materialGpu(editedPosition, 50, 100) - inherited.points[0]) < .0001f,
          "Native GPU branch did not inherit its ancestor optical table");
  TransferFunction local;
  for (auto &point : local.points) point = {1, 0, 0, .5f};
  peaksTransfer.overrides[child] = local;
  renderer.branchTransfer(peaksExploration, peaksTransfer);
  require(glm::length(renderer.materialGpu(editedPosition, 50, 100) - local.points[0]) < .0001f,
          "Native GPU branch did not apply its local TF override");
  peaksTransfer.representative = peaksExploration.hierarchy.representatives(1000);
  renderer.branchTransfer(peaksExploration, peaksTransfer);
  require(glm::length(renderer.materialGpu(editedPosition, 50, 100) - inherited.points[0]) < .0001f &&
              peaksTransfer.overrides[child]->points[0] == local.points[0],
          "Native GPU LOD must inherit visible TF without deleting hidden edits");

  MedicalVolume plateau;
  plateau.dimensions = {3, 3, 3}; plateau.density.assign(27, 40);
  const auto plateauTree = trilinearProductionTree(plateau);
  const TrilinearExploration plateauExploration(plateauTree, plateau);
  BranchTransfer colored(plateauExploration.hierarchy);
  TransferFunction red;
  for (auto &point : red.points) point = {1, 0, 0, .5f};
  colored.overrides[0] = red;
  renderer.upload(nativeDisplay(plateau));
  renderer.topology(plateauTree, plateauExploration, colored);
  require(renderer.classifyGpu({.137f, .71f, 1.23f}) == glm::vec2(0, 40),
          "Constant plateau must classify exactly without perturbation or uncertainty");
  Camera camera; camera.yaw = camera.pitch = 0;
  VolumeRenderSettings plain{false, false, false, .5f};
  const auto pixel = [&] {
    renderer.draw({0, 0, 64, 64}, camera, 40, 400, 1, 0, 0, false, -1, false, plain);
    glm::vec3 rgb;
    glReadPixels(32, 32, 1, 1, GL_RGB, GL_FLOAT, &rgb.x);
    return rgb;
  };
  const auto redPixel = pixel();
  require(redPixel.r > .5f && redPixel.g < .06f && redPixel.b < .08f,
          "Native DVR did not apply the local branch TF");
  require(renderer.pick({.5f, .5f}, {0, 0, 64, 64}, camera, 40, 400, 1, -1, plain) == 0 &&
              renderer.pick({.5f, .5f}, {0, 0, 64, 64}, camera, 40, 400, 1, 1, plain) == 0,
          "Native volume/slice picking did not link to the branch tree");
  renderer.selectBranch(0);
  const auto visibility = renderer.visibility({.5f, .5f}, {0, 0, 64, 64}, camera, 40, 400, 1, plain);
  require(visibility.w == 1 && std::abs(visibility.y - (1 - std::exp(-1.f))) < .005f,
          "GPU physical extinction differs from the native two-mm CPU ray");
  renderer.selectBranch(-1);
  for (auto &point : colored.overrides[0]->points) point.a = 0;
  renderer.branchTransfer(plateauExploration, colored);
  require(renderer.pick({.5f, .5f}, {0, 0, 64, 64}, camera, 40, 400, 1, -1, plain) == -1,
          "Native volume picking ignored transparent branch TF edits");
  colored.overrides[0].reset();
  TransferFunction green;
  for (auto &point : green.points) point = {0, 1, 0, .5f};
  renderer.transferFunction(green);
  renderer.branchTransfer(plateauExploration, colored);
  require(pixel().g > .5f, "Native branch did not restore its inherited global TF");

  MedicalVolume degenerate;
  degenerate.dimensions = {2, 2, 2};
  degenerate.density = {0, 1, 1, 0, 1, 0, 0, 1};
  const auto degenerateTree = trilinearProductionTree(degenerate);
  const TrilinearExploration degenerateExploration(degenerateTree, degenerate);
  BranchTransfer degenerateTransfer(degenerateExploration.hierarchy);
  renderer.upload(nativeDisplay(degenerate));
  renderer.topology(degenerateTree, degenerateExploration, degenerateTransfer);
  const glm::vec3 critical(.5f);
  const auto exact = trilinearProductionSample(degenerateTree, glm::dvec3(critical));
  require(renderer.classifyGpu(critical).x == -2 &&
              renderer.classify(critical).x == float(degenerateExploration.hierarchy.owner(exact.region)),
          "Uncertain degenerate GPU query must resolve on CPU, never invent an owner");
  require(source.density == original && glGetError() == GL_NO_ERROR,
          "Native GPU integration modified HU or produced an OpenGL error");
  std::cout << "Native GPU: " << certified << " certified regular samples, " << unresolved
            << " unresolved, " << peakCertified << " certified two-peak samples; CPU fallback, plateau, branch TF, picking and physical opacity passed\n";
  renderer.upload(display); // Clear borrowed pointers before local trees leave scope.
}
} // namespace topology::tests
