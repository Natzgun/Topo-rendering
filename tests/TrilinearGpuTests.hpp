#pragma once
#include "topology/graphics/VolumeRenderer.hpp"
#include "topology/graphics/Window.hpp"
#include "topology/medical/TrilinearCancellationConstruction.hpp"
#include <iostream>
#include <stdexcept>
#include <random>
#include <array>
#include <algorithm>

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
inline void nativeRestrictedFaceTests(VolumeRenderer &renderer) {
  // Real LiST cells: repeated y edges on only one x face. Comparing their
  // independently rounded interpolants used to report uncertainty even though
  // the restricted tensor is exactly independent of y. Test both directions,
  // face orientations and off-grid coordinates, not just constant whole cells.
  const std::array<std::array<float, 8>, 5> cells{{
      {{61, 67, 61, 55, 37, 42, 37, 77}},
      {{71, 84, 71, 72, 63, 47, 63, 63}},
      {{32, -30, 20, -30, 56, -4, 52, -4}},
      {{91, 87, 101, 87, 103, 83, 73, 83}},
      // Nearly cancelling x derivative: compare its bounds directly instead
      // of subtracting independently widened values near -73 HU.
      {{0, -60, -85, -72, -23, -85, -74, -80}}}};
  const std::array<glm::vec3, 4> positions{{
      {.676055908f, .016708374f, .376159668f},
      {.275680542f, .159439087f, .919555664f},
      {.042327881f, .839889526f, .169921875f},
      {.263183594f, .848464966f, .117996216f}}};
  unsigned checked = 0;
  for (const auto &values : cells) for (int sign : {-1, 1}) {
    std::array<int, 3> axes{{0, 1, 2}};
    do {
      MedicalVolume source;
      source.dimensions = {2, 2, 2};
      for (int i = 0; i < 8; ++i) {
        int corner = 0;
        for (int a = 0; a < 3; ++a) corner |= ((i >> a) & 1) << axes[a];
        source.density.push_back(sign * values[corner]);
      }
      const auto tree = trilinearProductionTree(source);
      const TrilinearExploration exploration(tree, source);
      BranchTransfer transfer(exploration.hierarchy);
      renderer.upload(nativeDisplay(source));
      renderer.topology(tree, exploration, transfer);
      for (const auto &position : positions) {
        glm::vec3 p;
        for (int a = 0; a < 3; ++a) p[a] = position[axes[a]];
        const auto exact = trilinearProductionSample(tree, glm::dvec3(p));
        const auto gpu = renderer.classifyGpu(p);
        if (gpu.x != float(exploration.hierarchy.owner(exact.region))) {
          std::cerr << "Restricted-face mismatch: axes " << axes[0] << axes[1] << axes[2]
                    << " sign " << sign << " p " << p.x << ',' << p.y << ',' << p.z
                    << " GPU " << gpu.x << " CPU " << exploration.hierarchy.owner(exact.region) << '\n';
          throw std::runtime_error("Restricted-face GPU ownership must certify the exact CPU owner");
        }
        ++checked;
      }
      renderer.upload(nativeDisplay(source));
    } while (std::next_permutation(axes.begin(), axes.end()));
  }
  std::cout << "Native restricted faces: " << checked << " certified exact agreements\n";
}
inline void cancellationGpuTests(VolumeRenderer &renderer) {
  const auto require = [](bool condition, const char *message) {
    if (!condition) throw std::runtime_error(message);
  };
  unsigned checked = 0;
  for (int sign : {-1, 1}) {
    MedicalVolume source;
    source.dimensions = {7, 3, 3};
    source.voxelToPatient[0] = {2, 0, 0, 0};
    source.voxelToPatient[1] = {1, 3, 0, 0};
    const float peaks[]{0, 8, 2, 6, 4, 5, 0};
    for (int z = 0; z < 3; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 7; ++x)
      source.density.push_back(sign*(peaks[x] - 10*(std::abs(y - 1) + std::abs(z - 1))));
    const auto original = source.density;
    const auto tree = trilinearProductionTree(source);
    const TrilinearExploration exploration(tree, source);
    const auto &h = exploration.hierarchy;
    const unsigned child = h.owner(trilinearProductionSample(tree, {5, 1, 1}).region);
    const int parent = h.branches[child].parent;
    require(parent >= 0 && h.branches[parent].parent >= 0, "GPU nested cancellation fixture lost its hierarchy");
    BranchTransfer transfer(h);
    TransferFunction ramp;
    for (unsigned i = 0; i < ramp.points.size(); ++i) {
      const float v = float(i)/(ramp.points.size() - 1);
      ramp.points[i] = {v, v*.5f, 1 - v, v};
    }
    renderer.upload(nativeDisplay(source));
    renderer.transferFunction(ramp);
    renderer.topology(tree, exploration, transfer);
    TrilinearCancellation state(h);
    const auto patient = glm::dvec3(glm::dmat4(source.voxelToPatient)*glm::dvec4(4.75, 1, 1, 1));
    TrilinearCancellationTube a{child, 2, {{-100, patient, 1, -12}, {100, patient, 2, 12}}};
    auto b = a; b.zone = unsigned(parent);
    state.append({child, {.5, 1}, {a, b}});
    const auto verify = [&] {
      renderer.cancellation(&state);
      for (float x : {0.f, .75f, 2.25f, 3.5f, 4.75f, 5.f, 5.5f})
        for (float y : {1.f, 1.125f, 1.5f}) {
          const glm::vec3 p(x, y, 1);
          const auto cpu = trilinearMaterialSample(tree, exploration, transfer, ramp, glm::dvec3(p), 0, 40, &state);
          const auto gpu = renderer.cancellationGpu(p);
          require(gpu.w == cpu.branch, "Cancellation changed GPU ownership or hid uncertainty");
          require(std::abs(gpu.x - cpu.displayValue) < 2e-5 &&
                      std::abs(gpu.y - cpu.cancellationBlend) < 2e-5 &&
                      gpu.z == cpu.cancellationTube,
                  "GPU tube scalar/blend/applicability differs from CPU reference");
          require(glm::length(renderer.materialGpu(p, 0, 40) - cpu.optical) < 2e-5,
                  "GPU cancellation material differs from CPU reference");
          ++checked;
        }
      // The original CT slice must not acquire transformed HU or TF color.
      Camera camera;
      renderer.draw({0, 0, 64, 64}, camera, 0, 40, 1, 0, 0, false, 1);
      std::vector<unsigned char> changed(64*64*3), unchanged(changed.size());
      glReadPixels(0, 0, 64, 64, GL_RGB, GL_UNSIGNED_BYTE, changed.data());
      renderer.cancellation(nullptr);
      renderer.draw({0, 0, 64, 64}, camera, 0, 40, 1, 0, 0, false, 1);
      glReadPixels(0, 0, 64, 64, GL_RGB, GL_UNSIGNED_BYTE, unchanged.data());
      require(changed == unchanged, "Cancellation overwrote the original grayscale CT slice");
      const VolumeRenderSettings plain{false, false, false, .5f};
      renderer.draw({0, 0, 64, 64}, camera, 0, 40, 1, 0, 0, false, -1, false, plain);
      glReadPixels(0, 0, 64, 64, GL_RGB, GL_UNSIGNED_BYTE, unchanged.data());
      renderer.cancellation(&state);
      renderer.draw({0, 0, 64, 64}, camera, 0, 40, 1, 0, 0, false, -1, false, plain);
      glReadPixels(0, 0, 64, 64, GL_RGB, GL_UNSIGNED_BYTE, changed.data());
      if (!state.operations().empty())
        require(changed != unchanged,
                "DVR ignored cancellation (possibly uniform-material classification shortcut)");
      else require(changed == unchanged, "Empty cancellation state changed original DVR");
    };
    verify();
    // Failed GPU upload must not discard the previously active snapshot.
    const glm::vec3 probe(4.75f, 1, 1);
    const auto snapshot = renderer.cancellationGpu(probe);
    TrilinearCancellation unsupported(h);
    auto tinyKeys = a;
    tinyKeys.points[0].value = 100;
    tinyKeys.points[1].value = 100 + 1e-10;
    unsupported.append({child, {}, {tinyKeys}});
    bool rejected = false;
    try { renderer.cancellation(&unsupported); }
    catch (const std::invalid_argument &) { rejected = true; }
    require(rejected && renderer.cancellationGpu(probe) == snapshot,
            "Unrepresentable GPU keys were accepted or corrupted the active snapshot");
    state.append({unsigned(parent), {.25, -2}, {}});
    verify();
    require(state.undo(), "Nested cancellation undo failed");
    verify();
    state.append({unsigned(parent), {0, 7}, {}});
    verify();
    require(state.undo() && state.undo(), "Canonical cancellation undo failed");
    verify();
    TrilinearPathOptions po; po.stepMm = .5;
    TrilinearRadiusOptions ro;
    ro.maximumMm = 1; ro.toleranceMm = .025; ro.subdivisionDepth = 6;
    const auto generated = trilinearConstructCancellation(tree, h, child, po, ro);
    require(generated.operation && !generated.flattening,
            "GPU fixture did not construct actual automatic child/parent tubes");
    state.append(*generated.operation);
    renderer.cancellation(&state);
    for (unsigned i = 0; i <= 32; ++i) {
      const glm::vec3 p(3 + i/16.f, 1, 1);
      const auto cpu = trilinearMaterialSample(tree, exploration, transfer, ramp, glm::dvec3(p), 0, 40, &state);
      const auto gpu = renderer.cancellationGpu(p);
      require(gpu.w == cpu.branch && std::abs(gpu.x - cpu.displayValue) < 2e-5 &&
                  std::abs(gpu.y - cpu.cancellationBlend) < 2e-5 && gpu.z == cpu.cancellationTube &&
                  glm::length(renderer.materialGpu(p, 0, 40) - cpu.optical) < 2e-5,
              "Automatically generated tube field differs between actual GPU and CPU");
      ++checked;
    }
    require(state.undo(), "Automatically generated GPU operation cannot be undone");
    renderer.cancellation(&state);
    require(source.density == original && glGetError() == GL_NO_ERROR, "Cancellation mutated HU or caused GL errors");
    renderer.upload(nativeDisplay(source));
  }
  std::cout << "Cancellation CPU/GPU: " << checked << " transformed scalar/material agreements, nested/flatten/undo, original CT preserved\n";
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
  peaksTransfer.representative = peaksExploration.hierarchy.representatives(0);
  const glm::vec3 a(.75f, 1, 1), b(3.25f, 1, 1), same(1.25f, 1, 1);
  const auto ownerA = renderer.classifyGpu(a), ownerB = renderer.classifyGpu(b);
  require(ownerA.y == 75 && ownerB.y == 75 && ownerA.x >= 0 && ownerB.x >= 0 &&
              ownerA.x != ownerB.x && renderer.classifyGpu(same) == ownerA,
          "Equal-HU disconnected contour/same-contour GPU control failed");
  peaksTransfer.overrides[int(ownerA.x)] = local;
  TransferFunction blue;
  for (auto &point : blue.points) point = {0, 0, 1, 0};
  peaksTransfer.overrides[int(ownerB.x)] = blue;
  renderer.branchTransfer(peaksExploration, peaksTransfer);
  renderer.selectBranch(-1); // No gold, isolation, guides or HU band.
  require(glm::length(renderer.materialGpu(a, 50, 100) - local.points[0]) < .0001f &&
              glm::length(renderer.materialGpu(b, 50, 100) - blue.points[0]) < .0001f,
          "Same-HU branches did not receive independent red/opaque and blue/transparent TFs");
  TransferFunction ramp;
  ramp.domain = TransferFunction::Domain{50, 100};
  peaksTransfer.overrides[int(ownerA.x)] = ramp;
  renderer.branchTransfer(peaksExploration, peaksTransfer);
  const auto pinned = renderer.materialGpu(a, 50, 100);
  // The existing 512-entry GPU LUT straddles interior control knots (including
  // .75). Compare its interpolation explicitly, not an exact 5-knot CPU curve.
  const auto rampTable = ramp.table();
  const float index = .75f * (rampTable.size() - 1);
  const auto expectedPinned = glm::mix(rampTable[unsigned(index)], rampTable[unsigned(index) + 1],
      index - std::floor(index));
  require(glm::length(pinned - expectedPinned) < .00001f &&
              glm::length(pinned - ramp.sampleScalar(75, 50, 100)) < .001f &&
              glm::length(renderer.materialGpu(a, -600, 1500) - pinned) < .0001f,
          "GPU pinned local HU axis differs from CPU or moves with the shared window");
  peaksTransfer.remember(unsigned(ownerA.x));
  peaksTransfer.overrides[int(ownerA.x)]->domain->center = 150;
  renderer.branchTransfer(peaksExploration, peaksTransfer);
  require(glm::length(renderer.materialGpu(a, 50, 100) - pinned) > .1f &&
              glm::length(renderer.materialGpu(b, 50, 100) - blue.points[0]) < .0001f,
          "GPU local domain edit changed unrelated material");
  require(peaksTransfer.undo(), "GPU TF edit undo unavailable");
  renderer.branchTransfer(peaksExploration, peaksTransfer);
  require(glm::length(renderer.materialGpu(a, 50, 100) - pinned) < .0001f,
          "GPU did not restore the local domain after undo");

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
  renderer.draw({0, 0, 64, 64}, camera, 40, 400, 1, 0, 0, false, 1, false, plain);
  glm::vec3 referenceGray;
  glReadPixels(32, 32, 1, 1, GL_RGB, GL_FLOAT, &referenceGray.x);
  require(glm::length(referenceGray - glm::vec3(.5f)) < .005f,
          "Native reference CT was colored by topology domain or local transfer material");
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

  for (bool interiorSaddles : {false, true}) {
    MedicalVolume criticalCell;
    criticalCell.dimensions = {2, 2, 2};
    for (int z = 0; z < 2; ++z) for (int y = 0; y < 2; ++y) for (int x = 0; x < 2; ++x) {
      const glm::dvec3 p = glm::dvec3(x, y, z) - .5;
      criticalCell.density.push_back(float(interiorSaddles
          ? p.x*p.y*p.z - (p.x + p.y + p.z)/8 : p.x*p.y + double(z)/16));
    }
    const auto criticalTree = trilinearProductionTree(criticalCell);
    const TrilinearExploration criticalExploration(criticalTree, criticalCell);
    BranchTransfer criticalTransfer(criticalExploration.hierarchy);
    renderer.upload(nativeDisplay(criticalCell));
    renderer.topology(criticalTree, criticalExploration, criticalTransfer);
    const auto cpu = trilinearProductionSample(criticalTree, {.5, .5, .5});
    const auto gpu = renderer.classifyGpu(glm::vec3(.5f));
    std::cout << (interiorSaddles ? "Interior" : "Face") << " saddle continuous probe: GPU "
              << gpu.x << ", HU " << gpu.y << "; CPU "
              << criticalExploration.hierarchy.owner(cpu.region) << ", HU " << cpu.value << std::endl;
    require(gpu.x >= 0 && gpu.x == float(criticalExploration.hierarchy.owner(cpu.region)) &&
                gpu.y == cpu.value.convert_to<float>(),
            "Explicit face/interior saddle fixture lost continuous GPU ownership");
    if (!interiorSaddles) {
      require(cpu.region.kind == ContourRegion::Kind::Arc && cpu.value == TrilinearRational(1, 32),
              "Vertex-free GPU zone fixture changed");
      for (const auto &native : criticalTree.vertexRegions)
        require(native.kind != cpu.region.kind || native.index != cpu.region.index,
                "Continuous GPU fixture no longer tests a vertex-free zone");
      for (float y : {.5f - std::ldexp(1.f, -20), .5f + std::ldexp(1.f, -20)}) {
        const glm::vec3 nearConstant(.5f, y, .5f);
        const auto exact = trilinearProductionSample(criticalTree, glm::dvec3(nearConstant));
        const auto nearby = renderer.classifyGpu(nearConstant);
        require(nearby.x == float(criticalExploration.hierarchy.owner(exact.region)),
                "Near-constant dyadic axis predicate lost certified contour ownership");
      }
    }
    renderer.upload(display); // Release borrowed fixture before its destruction.
  }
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
inline void nativeSaddlePrecisionTests(VolumeRenderer &renderer) {
  // f = 3x + 2y - 5xy - z has a face saddle at the non-binary height 6/5.
  // Nearby samples require both tighter tensor arithmetic and an exactly
  // enclosed saddle residual, rather than rounding the saddle to one float.
  MedicalVolume source;
  source.dimensions = {2, 2, 2};
  source.density = {0, 3, 2, 0, -1, 2, 1, -1};
  const auto tree = trilinearProductionTree(source);
  const TrilinearExploration exploration(tree, source);
  BranchTransfer transfer(exploration.hierarchy);
  renderer.upload(nativeDisplay(source));
  renderer.topology(tree, exploration, transfer);
  unsigned certified = 0;
  for (float dx : {-.0001f, .0001f}) for (float dy : {-.0001f, .0001f}) {
    const glm::vec3 p(.4f + dx, .6f + dy, 0);
    const auto exact = trilinearProductionSample(tree, glm::dvec3(p));
    const auto gpu = renderer.classifyGpu(p);
    const auto owner = float(exploration.hierarchy.owner(exact.region));
    if (gpu.x == -2) {
      if (glfwExtensionSupported("GL_ARB_gpu_shader_fp64"))
        throw std::runtime_error("FP64 refinement must certify samples on both sides of a rational saddle");
      if (renderer.classify(p).x != owner) throw std::runtime_error("Saddle fallback lost exact ownership");
    } else {
      if (gpu.x != owner) throw std::runtime_error("Refined saddle classification disagrees with exact CPU");
      ++certified;
    }
  }
  std::cout << "Native saddle refinement: " << certified << " certified exact agreements\n";
  renderer.upload(nativeDisplay(source));
  // Real ray samples with an exactly zero linear derivative on the chosen
  // face, but no identical native edge coefficients. The 29/64 case also
  // exercises a phase that is not a single power of two.
  const std::array<std::array<float, 8>, 2> faces{{
      {{78, 83, 85, 111, 81, 63, 60, 91}},
      {{69, 51, 40, 35, 90, 48, 125, 70}}}};
  const std::array<glm::vec3, 2> positions{{
      {.114780426f, .196323395f, .25f},
      {.812744141f, .719749451f, .453125f}}};
  for (unsigned i = 0; i < faces.size(); ++i) for (int sign : {-1, 1}) {
    MedicalVolume cell;
    cell.dimensions = {2, 2, 2};
    for (auto value : faces[i]) cell.density.push_back(sign*value);
    const auto faceTree = trilinearProductionTree(cell);
    const TrilinearExploration faceExploration(faceTree, cell);
    BranchTransfer faceTransfer(faceExploration.hierarchy);
    renderer.upload(nativeDisplay(cell));
    renderer.topology(faceTree, faceExploration, faceTransfer);
    const auto exact = trilinearProductionSample(faceTree, glm::dvec3(positions[i]));
    const auto gpu = renderer.classifyGpu(positions[i]);
    if (gpu.x == -2 && glfwExtensionSupported("GL_ARB_gpu_shader_fp64"))
      throw std::runtime_error("Exactly zero restricted derivative must be certified on FP64 GPUs");
    if (renderer.classify(positions[i]).x != float(faceExploration.hierarchy.owner(exact.region)))
      throw std::runtime_error("Exact linear tie changed contour ownership");
    renderer.upload(nativeDisplay(cell));
  }
}
} // namespace topology::tests
