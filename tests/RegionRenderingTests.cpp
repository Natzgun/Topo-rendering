#include "topology/graphics/VolumeRenderer.hpp"
#include "topology/graphics/Window.hpp"
#include <iostream>

using namespace topology;
namespace {
void require(bool value, const char *message) {
  if (!value) throw std::runtime_error(message);
}
void check(VolumeRenderer &renderer, const OrganVolume &volume,
           const ContourBranches &branches, const std::vector<unsigned> &owners) {
  renderer.selectBranch(-1);
  std::vector<glm::vec4> baseline;
  std::vector<glm::vec3> positions;
  std::vector<unsigned> expectedOwners;
  for (unsigned i = 0; i < owners.size(); ++i) {
    // Probe regular interior positions, not unstable critical-center ties after
    // normalized texture-coordinate round trips.
    const auto p = glm::clamp(glm::vec3(volume.coordinates(i)) + glm::vec3(.17f, .23f, .31f),
        glm::vec3(.1f), glm::vec3(volume.dimensions - 1) - .1f);
    positions.push_back(p);
    const auto owner = renderer.classify(p);
    require(owner.x >= 0, "Probe outside certified GPU field");
    expectedOwners.push_back(unsigned(owner.x));
    baseline.push_back(renderer.materialGpu(p, 50, 200));
  }
  std::vector<uint8_t> selected(branches.branches.size());
  for (unsigned i = 0; i < selected.size(); ++i) selected[i] = i % 2 == 0;
  renderer.selectBranches(selected);
  std::vector<uint8_t> uploaded(selected.size());
  glGetBufferSubData(GL_TEXTURE_BUFFER, 0, uploaded.size(), uploaded.data());
  require(uploaded == selected, "Selection buffer upload changed bytes");
  for (unsigned i = 0; i < owners.size(); ++i) {
    require(baseline[i].r >= 0, "Uncertified GPU fixture");
    const auto material = renderer.materialGpu(positions[i], 50, 200);
    const auto expected = selected.at(expectedOwners[i])
        ? glm::mix(glm::vec3(baseline[i]), glm::vec3(1, .76f, .30f), .7f)
        : glm::vec3(baseline[i]);
    if (glm::length(glm::vec3(material) - expected) >= 1e-5f ||
        std::abs(material.a - baseline[i].a) >= 1e-6f) {
      const auto gpuOwner = renderer.classify(positions[i]);
      std::cerr << "sample " << i << " owner " << expectedOwners[i] << " selected " << int(selected.at(expectedOwners[i]))
                << " GPU owner " << gpuOwner.x
                << " base " << baseline[i].r << ',' << baseline[i].g << ',' << baseline[i].b << ',' << baseline[i].a
                << " got " << material.r << ',' << material.g << ',' << material.b << ',' << material.a
                << " expected " << expected.r << ',' << expected.g << ',' << expected.b << '\n';
    }
    require(glm::length(glm::vec3(material) - expected) < 1e-5f &&
        std::abs(material.a - baseline[i].a) < 1e-6f, "GPU selected wrong original branch");
  }
  std::fill(selected.begin(), selected.end(), 1);
  renderer.selectBranches(selected);
  Camera camera; camera.yaw = camera.pitch = 0; camera.distance = 5;
  VolumeRenderSettings settings;
  settings.shading = settings.jitter = false;
  settings.contextOpacity = 0;
  const auto visibility = renderer.visibility({.5f, .5f}, {0, 0, 100, 100},
      camera, 50, 200, 1, settings);
  require(visibility.w == 1 && visibility.y > 0, "Union selection missing from GPU focus query");
  renderer.selectBranches({});
  require(renderer.visibility({.5f, .5f}, {0, 0, 100, 100}, camera, 50, 200, 1, settings).w == 0,
      "Cleared union retained GPU focus");
}
}
int main() try {
  Window window(true);
  OrganVolume volume;
  volume.dimensions = {5, 3, 3};
  for (int z = 0; z < 3; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 5; ++x)
    volume.density.push_back((x == 1 || x == 3) && y == 1 && z == 1 ? 100 : 0);
  volume.mask.assign(volume.density.size(), 1); volume.count = volume.mask.size();
  volume.setField(ScalarField::Hounsfield);
  VolumeRenderer renderer;
  renderer.upload(volume);
  TransferFunction tf;
  for (auto &p : tf.points) p = {.2f, .3f, .4f, .125f};
  renderer.transferFunction(tf);
  const auto segmentation = volumeContourSegmentation(volume, ScalarField::Hounsfield, true);
  const ContourBranches branches(segmentation.graph);
  BranchTransfer transfer(branches);
  renderer.topology(segmentation, branches);
  std::vector<unsigned> owners;
  for (auto r : segmentation.voxelRegions) owners.push_back(branches.owner(r));
  check(renderer, volume, branches, owners);
  transfer.representative = branches.representatives(1000);
  renderer.branchTransfer(segmentation, branches, transfer);
  check(renderer, volume, branches, owners);
  renderer.upload(volume);
  MedicalVolume native;
  native.dimensions = volume.dimensions; native.density = volume.density;
  const auto tree = trilinearProductionTree(native);
  const TrilinearExploration exploration(tree, native);
  BranchTransfer nativeTransfer(exploration.hierarchy);
  renderer.topology(tree, exploration, nativeTransfer);
  check(renderer, volume, exploration.hierarchy, exploration.nativeBranch);
  nativeTransfer.representative = exploration.hierarchy.representatives(1000);
  renderer.branchTransfer(exploration, nativeTransfer);
  check(renderer, volume, exploration.hierarchy, exploration.nativeBranch);
  renderer.upload(volume);
  require(glGetError() == GL_NO_ERROR, "Region rendering caused OpenGL error");
  std::cout << "PASS PL/native GPU union ownership, grouped IDs and focus\n";
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << '\n';
  return 1;
}
