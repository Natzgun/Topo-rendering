#include "topology/medical/TrilinearRay.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition) throw std::runtime_error(message);
}
TransferFunction uniform(glm::vec4 value) {
  TransferFunction tf;
  for (auto &point : tf.points) point = value;
  return tf;
}
} // namespace
int main() {
  try {
    MedicalVolume source;
    source.dimensions = {5, 3, 3};
    source.voxelToPatient[0][0] = -2;
    source.voxelToPatient[1][0] = 1;
    source.voxelToPatient[1][1] = 3;
    source.voxelToPatient[2][2] = 5;
    for (int z = 0; z < 3; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 5; ++x)
      source.density.push_back((x == 1 || x == 3) && y == 1 && z == 1 ? 100 : 0);
    const auto original = source.density;
    const auto tree = trilinearProductionTree(source);
    const TrilinearExploration exploration(tree, source);
    BranchTransfer transfer(exploration.hierarchy);
    const auto global = uniform({.2f, .3f, .4f, .125f});
    const glm::dvec3 position(.75, 1, 1);
    const auto sample = trilinearMaterialSample(tree, exploration, transfer, global, position, 50, 100);
    require(sample.hu == 75 && sample.branch >= 0 && sample.transferSource == -1 && sample.optical == global.points[0],
            "Stage5 must evaluate trilinear HU and classify before optical lookup");
    const int branch = sample.branch, parent = exploration.hierarchy.branches[branch].parent;
    require(parent >= 0, "Two-peak fixture lost its child branch");
    transfer.overrides[parent] = uniform({0, 1, 0, .25f});
    require(trilinearMaterialSample(tree, exploration, transfer, global, position, 50, 100).transferSource == parent,
            "Branch material did not inherit its ancestor TF");
    transfer.overrides[branch] = uniform({1, 0, 0, .5f});
    require(trilinearMaterialSample(tree, exploration, transfer, global, position, 50, 100).optical.r == 1,
            "Local TF did not override inheritance");
    transfer.representative = exploration.hierarchy.representatives(1000);
    const auto hidden = trilinearMaterialSample(tree, exploration, transfer, global, position, 50, 100);
    require(hidden.transferSource == parent && transfer.overrides[branch]->points[0].r == 1,
            "LOD grouping must inherit visible TF without erasing hidden local edits");
    // Independent geometric oracle: x=2 is identically zero. Positive contours
    // cannot cross that plane; .75 and 1.25 lie on one closed peak contour.
    transfer.representative = exploration.hierarchy.representatives(0);
    const glm::dvec3 otherPosition(3.25, 1, 1), sameContour(1.25, 1, 1);
    const auto other = trilinearMaterialSample(tree, exploration, transfer, global, otherPosition, 50, 100);
    const auto control = trilinearMaterialSample(tree, exploration, transfer, global, sameContour, 50, 100);
    require(other.hu == sample.hu && other.branch != branch && control.branch == branch &&
                control.region.kind == sample.region.kind && control.region.index == sample.region.index,
            "Equal-HU disconnected contour/control correspondence failed");
    transfer.overrides[other.branch] = uniform({0, 0, 1, 0});
    auto &local = *transfer.overrides[branch];
    local = TransferFunction{};
    local.domain = TransferFunction::Domain{50, 100};
    const auto materialA = trilinearMaterialSample(tree, exploration, transfer, global, position, 50, 100);
    const auto materialB = trilinearMaterialSample(tree, exploration, transfer, global, otherPosition, 50, 100);
    transfer.remember(branch);
    local.domain->center = 150;
    const auto changedA = trilinearMaterialSample(tree, exploration, transfer, global, position, 50, 100);
    require(changedA.optical != materialA.optical &&
                trilinearMaterialSample(tree, exploration, transfer, global, otherPosition, 50, 100).optical == materialB.optical,
            "Local scalar domain edit changed the other contour");
    require(trilinearMaterialSample(tree, exploration, transfer, global, position, -600, 1500).optical == changedA.optical,
            "Shared window moved a pinned local curve");
    require(transfer.undo() &&
                trilinearMaterialSample(tree, exploration, transfer, global, position, 50, 100).optical == materialA.optical,
            "TF undo did not restore its scalar domain");
    transfer.remember(branch);
    transfer.overrides[branch].reset();
    require(transfer.undo() &&
                trilinearMaterialSample(tree, exploration, transfer, global, position, 50, 100).optical == materialA.optical,
            "Inherit/undo lost the saved local curve");
    transfer.representative = exploration.hierarchy.representatives(1000);
    transfer.representative = exploration.hierarchy.representatives(0);
    require(trilinearMaterialSample(tree, exploration, transfer, global, position, 50, 100).optical == materialA.optical &&
                trilinearMaterialSample(tree, exploration, transfer, global, otherPosition, 50, 100).optical == materialB.optical,
            "Collapse/expand lost independent scalar domains or TFs");
    transfer = BranchTransfer(exploration.hierarchy);
    TrilinearRaySettings settings;
    settings.stepMm = .7;
    const auto ray = trilinearRay(tree, exploration, transfer, global, {-1, 1, 1}, {1, 0, 0}, settings);
    require(std::abs(ray.distanceMm - 8) < 1e-12 && std::abs(ray.transmittance - std::exp(-1.)) < 1e-12 &&
                std::abs(ray.premultiplied.a - (1 - std::exp(-1.))) < 1e-12,
            "Physical Beer-Lambert integration or partial final segment is incorrect");
    settings.stepMm = .31;
    const auto fine = trilinearRay(tree, exploration, transfer, global, {-1, 1, 1}, {1, 0, 0}, settings);
    require(glm::length(fine.premultiplied - ray.premultiplied) < 1e-7 &&
                std::abs(fine.transmittance - ray.transmittance) < 1e-12 && fine.firstBranch >= 0,
            "Uniform extinction changed with physical sampling distance");
    const auto sheared = trilinearRay(tree, exploration, transfer, global, {1, -1, 1}, {0, 1, 0}, settings);
    require(std::abs(sheared.distanceMm - 2*std::sqrt(10.)) < 1e-12 &&
                std::abs(sheared.transmittance - std::exp(-.125*sheared.distanceMm)) < 1e-12,
            "Physical ray integration ignored affine shear");
    auto focusSettings = settings;
    focusSettings.stepMm = .25;
    focusSettings.selectedBranch = branch;
    focusSettings.contextOpacity = 0;
    const auto isolated = trilinearRay(tree, exploration, transfer, global, {-1, 1, 1}, {1, 0, 0}, focusSettings);
    require(isolated.firstBranch == branch && std::abs(isolated.transmittance - std::exp(-.5)) < 1e-12,
             "CPU query fallback ignored selected-branch context extinction");
    std::vector<uint8_t> branchMask(exploration.hierarchy.branches.size(), 0);
    branchMask[branch] = 1;
    auto unionSettings = focusSettings;
    unionSettings.selectedBranch = -1;
    unionSettings.selectedBranches = &branchMask;
    const auto unionRay = trilinearRay(tree, exploration, transfer, global, {-1, 1, 1}, {1, 0, 0}, unionSettings);
    require(glm::length(unionRay.premultiplied - isolated.premultiplied) < 1e-12,
            "Original-ID union disagrees with isolated ungrouped branch");
    std::fill(branchMask.begin(), branchMask.end(), 1);
    const auto allRay = trilinearRay(tree, exploration, transfer, global, {-1, 1, 1}, {1, 0, 0}, unionSettings);
    require(std::abs(allRay.transmittance - ray.transmittance) < 1e-12,
            "Selecting all original branches lost part of the field");
    std::fill(branchMask.begin(), branchMask.end(), 0);
    require(std::abs(trilinearRay(tree, exploration, transfer, global, {-1, 1, 1}, {1, 0, 0},
        unionSettings).transmittance - ray.transmittance) < 1e-12, "Empty union did not disable focus");
    std::fill(branchMask.begin(), branchMask.end(), 0); branchMask[branch] = 1;
    transfer.representative = exploration.hierarchy.representatives(1000);
    require(glm::length(trilinearRay(tree, exploration, transfer, global, {-1, 1, 1}, {1, 0, 0},
        unionSettings).premultiplied - unionRay.premultiplied) < 1e-12, "Grouping changed original-ID union");
    transfer = BranchTransfer(exploration.hierarchy);
    focusSettings.band = true;
    focusSettings.bandCenterHu = 50;
    focusSettings.bandWidthHu = 100;
    const auto isolatedBand = trilinearRay(tree, exploration, transfer, global,
        {-1, 1, 1}, {1, 0, 0}, focusSettings);
    require(isolatedBand.firstBranch == branch &&
                std::abs(isolatedBand.transmittance - std::exp(-1.)) < 1e-12,
            "Scalar-band overlay must not resurrect isolated nonselected context");
    focusSettings.band = false;
    focusSettings.selectedBranch = parent;
    focusSettings.contextOpacity = 1;
    focusSettings.revealFocus = true;
    focusSettings.focusTransmittance = .8;
    const auto revealed = trilinearRay(tree, exploration, transfer, global, {-1, 1, 1}, {1, 0, 0}, focusSettings);
    require(std::abs(revealed.firstFocusTransmittance - .8) < 1e-12 && revealed.foregroundScale < 1,
            "CPU query fallback did not reproduce foreground focus transmittance");
    const auto transparent = uniform({1, 0, 0, 0});
    require(trilinearRay(tree, exploration, transfer, transparent, {-1, 1, 1}, {1, 0, 0}).firstBranch == -1,
            "Transparent material must not be picked");
    require(trilinearRay(tree, exploration, transfer, global, {-1, -1, 1}, {1, 0, 0}).samples == 0 &&
                trilinearMaterialSample(tree, exploration, transfer, global, {-.01, 1, 1}, 50, 100).branch == -1,
            "Ray/reference material extrapolated beyond the native box");
    settings.maxSamples = 1;
    bool refused = false;
    try { trilinearRay(tree, exploration, transfer, global, {-1, 1, 1}, {1, 0, 0}, settings); }
    catch (const std::length_error &) { refused = true; }
    require(refused, "Ray silently coarsened its physical sampling to fit a budget");
    bool invalid = false;
    try { trilinearRay(tree, exploration, transfer, global, {-1, 1, 1}, {0, 0, 0}); }
    catch (const std::invalid_argument &) { invalid = true; }
    require(invalid, "Ray accepted a zero direction");
    settings.maxSamples = 1000;
    TrilinearBuildOptions options;
    options.cancelled = [] { return true; };
    bool cancelled = false;
    try { trilinearRay(tree, exploration, transfer, global, {-1, 1, 1}, {1, 0, 0}, settings, options); }
    catch (const TrilinearBuildCancelled &) { cancelled = true; }
    require(cancelled && source.density == original, "Ray reference ignored cancellation or modified HU");
    std::cout << "PASS exact stage5 CPU classification, inherited TF and physical ray composition\n";
  } catch (const std::exception &error) { std::cerr << "FAIL: " << error.what() << '\n'; return 1; }
}
