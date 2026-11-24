#include "topology/medical/MedicalStudy.hpp"
#include "topology/medical/TrilinearExploration.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>

using namespace topology;
namespace {
void require(bool value, const char *message) {
  if (!value) throw std::runtime_error(message);
}
void close(double actual, double expected, const char *message) {
  require(std::abs(actual - expected) < 1e-12, message);
}
}
int main(int argc, char **argv) try {
  MedicalVolume source;
  source.dimensions = {5, 3, 3};
  source.density.assign(45, 0); source.labels.assign(45, 0);
  source.voxelToPatient[0][0] = 2; source.voxelToPatient[1][1] = 3; source.voxelToPatient[2][2] = 4;
  source.density[21] = 100; source.density[36] = 80; source.density[23] = 100;
  source.labels[21] = source.labels[36] = source.labels[23] = 2;
  source.caseNumber = 8; source.ctFile = "volume-8.nii"; source.labelsFile = "segmentation-8.nii";
  const auto originalDensity = source.density;
  const auto reference = medicalLabelComponent(source, {1, 1, 1}, 2);
  require(reference.sourceIds == std::vector<unsigned>({21, 36}), "Reference merged separate lesions or stayed 2D");
  require(medicalLabelComponent(source, {1, 1, 2}, 2).sourceIds == reference.sourceIds,
          "Same lesion has seed-dependent membership");
  auto v = cropRectangularVolume(source, {{0, 0, 0}, source.dimensions}, ScalarField::Hounsfield);
  const auto global = selectHuInterval(v, 80, 100);
  const auto connected = selectHuInterval(v, 80, 100, glm::ivec3(1, 1, 1));
  require(std::count(global.begin(), global.end(), 1) == 3 &&
      std::count(connected.begin(), connected.end(), 1) == 2, "HU comparator membership incorrect");
  const auto bounded = selectHuInterval(v, 80, 100, glm::ivec3(1, 1, 1), 3.f);
  require(bounded[21] && std::count(bounded.begin(), bounded.end(), 1) == 1,
          "Local focus ignored physical slice spacing");
  require(selectHuInterval(v, 80, 100, glm::ivec3(1, 1, 1), 4.f) == connected,
          "Local focus excluded a connected voxel on the radius boundary");
  auto bridge = v;
  bridge.density[22] = 100;
  const auto limitedBridge = selectHuInterval(bridge, 80, 100, glm::ivec3(1, 1, 1), 3.f);
  require(limitedBridge[21] && limitedBridge[22] && !limitedBridge[23],
          "Local focus crossed the radius through a same-HU bridge");
  const auto g = evaluateMedicalSelection(source, v, global, reference);
  const auto c = evaluateMedicalSelection(source, v, connected, reference);
  close(g.coverage, 1, "Global coverage"); close(*g.purity, 2./3, "Global purity");
  close(g.dice, .8, "Global Dice"); close(g.voxelMm3, 24, "Physical volume estimate");
  require(g.outside() == 1 && g.reference == 2, "Global confusion counts");
  close(c.coverage, 1, "Connected coverage"); close(*c.purity, 1, "Connected purity"); close(c.dice, 1, "Connected Dice");
  auto withoutLabels = source; withoutLabels.labels.assign(45, 1);
  const auto otherVolume = cropRectangularVolume(withoutLabels, {{0, 0, 0}, source.dimensions}, ScalarField::Hounsfield);
  require(selectHuInterval(otherVolume, 80, 100, glm::ivec3(1, 1, 1)) == connected, "Labels leaked into comparator");
  const auto empty = selectHuInterval(v, 101, 200, glm::ivec3(1, 1, 1));
  const auto e = evaluateMedicalSelection(source, v, empty, reference);
  require(e.selected == 0 && !e.purity && e.coverage == 0 && e.dice == 0, "Empty selection metrics");
  auto crop = cropRectangularVolume(source, {{0, 0, 0}, {5, 3, 2}}, ScalarField::Hounsfield);
  const auto clipped = evaluateMedicalSelection(source, crop, selectHuInterval(crop, 80, 100, glm::ivec3(1, 1, 1)), reference);
  close(clipped.coverage, .5, "Clipped reference falsely recovered whole lesion");
  close(clipped.coverageInDomain, 1, "Within-domain coverage"); close(clipped.domainFraction, .5, "Crop fraction");
  bool rejected = false;
  try { selectHuInterval(v, 100, 80); } catch (const std::invalid_argument &) { rejected = true; }
  require(rejected, "Inverted HU range accepted");
  rejected = false;
  try { medicalLabelComponent(source, {0, 0, 0}, 2); } catch (const std::invalid_argument &) { rejected = true; }
  require(rejected, "Wrong reference label seed accepted");
  auto diagonal = source; diagonal.labels.assign(45, 0); diagonal.labels[0] = diagonal.labels[6] = 2;
  require(medicalLabelComponent(diagonal, {0, 0, 0}, 2).sourceIds.size() == 1, "Reference used diagonal connectivity");
  const auto fingerprint = medicalStudyFingerprint(source);
  require(fingerprint.size() == 64 && fingerprint != medicalStudyFingerprint(withoutLabels), "Missing annotation provenance");
  StudyProtocol protocol;
  protocol.seed = {1, 1, 1}; protocol.method = "hu-interval"; protocol.algorithm = protocol.method;
  protocol.interpolant = "native-samples-6-neighbor"; protocol.huLow = 80; protocol.huHigh = 100;
  protocol.notes = "=1+1,\"quoted\"\nline"; protocol.trial = "test,\"trial\""; protocol.elapsedSeconds = 1.25;
  protocol.selectionEdits = 2;
  auto first = captureMedicalStudy(source, v, global, reference, protocol, "/data/CT", fingerprint);
  protocol.method = protocol.algorithm = "hu-connected-6";
  auto second = captureMedicalStudy(source, v, connected, reference, protocol, "/data/CT", fingerprint);
  protocol.method = "topology"; protocol.algorithm = "contour-trilinear"; protocol.regionIds = {2, 4};
  protocol.elapsedSeconds.reset();
  auto third = captureMedicalStudy(source, v, empty, reference, protocol, "/data/CT", fingerprint);
  std::vector<uint8_t> restored(v.mask.size(), 0);
  for (auto run : first.selectionRuns)
    std::fill(restored.begin() + run.first, restored.begin() + run.first + run.second, 1);
  require(restored == global, "Export mask runs changed selection");
  require(source.density == originalDensity, "Study analysis changed HU");
  // Negative control: annotations differ, but the scalar field contains no
  // separating information. Neither a branch nor seeded HU connectivity can
  // isolate the labeled center of this connected constant field.
  MedicalVolume constant;
  constant.dimensions = {3, 3, 3};
  constant.density.assign(27, 40); constant.labels.assign(27, 1); constant.labels[13] = 2;
  const auto constantTree = trilinearProductionTree(constant);
  const TrilinearExploration constantExploration(constantTree, constant);
  require(constantTree.nodes.size() == 1 && constantExploration.hierarchy.branches.size() == 1,
          "Constant negative control unexpectedly contains separable branches");
  const auto constantVolume = cropRectangularVolume(constant, {{0, 0, 0}, {3, 3, 3}}, ScalarField::Hounsfield);
  const auto constantReference = medicalLabelComponent(constant, {1, 1, 1}, 2);
  std::vector<uint8_t> oneBranch(27, 1);
  const auto negative = evaluateMedicalSelection(constant, constantVolume, oneBranch, constantReference);
  require(selectHuInterval(constantVolume, 40, 40, glm::ivec3(1, 1, 1)) == oneBranch &&
      negative.coverage == 1 && negative.outside() == 26,
      "Negative control falsely reported anatomical separation");
  if (argc == 2) std::cout << exportMedicalStudy({first, second, third}, argv[1]) << '\n';
  std::cout << "PASS HU/connected selectors, 3D lesion metrics, clipped/empty cases and provenance\n";
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << '\n';
  return 1;
}
