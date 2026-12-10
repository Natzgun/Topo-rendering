// The four viewer trees built without UI, with the configuration of the viewer
// (docs/plan-pruebas.md, step 2 and test 0).
#include "topology/medical/ViewerTrees.hpp"
#include "topology/medical/ReferenceCase.hpp"
#include "topology/medical/VolumeTopology.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

using namespace topology;
namespace {
int failures = 0;
void check(bool condition, const std::string &message) {
  if (!condition) {
    ++failures;
    std::cerr << "FAIL: " << message << '\n';
  }
}
// A rough denoised-like field with fractional values.
std::shared_ptr<MedicalVolume> field(glm::ivec3 d, bool denoised) {
  auto volume = std::make_shared<MedicalVolume>();
  volume->dimensions = d;
  volume->voxelToPatient = glm::mat4(1.5f);
  volume->voxelToPatient[3] = {0, 0, 0, 1};
  for (int z = 0; z < d.z; ++z)
    for (int y = 0; y < d.y; ++y)
      for (int x = 0; x < d.x; ++x)
        volume->density.push_back(float((x * 7919 + y * 4729 + z * 9973 + x * y * z * 31) % 997) +
                                  (denoised ? .25f : 0.f));
  if (denoised) volume->analysisField = "field.nii.gz";
  return volume;
}
const TreeVariant &variant(const EvaluationTree &tree, const std::string &criterion) {
  for (const auto &v : tree.variants)
    if (v.criterion == criterion) return v;
  throw std::runtime_error("Missing variant " + criterion);
}
} // namespace

int main() {
  check(automaticPrePruningHu(65535) == 0 && automaticPrePruningHu(65536) == 20,
        "automatic detail prunes 20 HU from 65536 samples");
  check(std::string(viewerTreeKey(ViewerTree::Join)) == "merge" && viewerTreeFromKey("split") == ViewerTree::Split &&
            viewerTreeFromKey("contour") == ViewerTree::ContourPL &&
            viewerTreeFromKey("trilinear") == ViewerTree::Trilinear,
        "tree keys match the --medical-mode names");

  const auto small = field({9, 8, 7}, true);
  for (const auto kind : {ViewerTree::Trilinear, ViewerTree::ContourPL, ViewerTree::Join, ViewerTree::Split}) {
    const std::string name = std::string(viewerTreeKey(kind)) + ": ";
    const auto tree = buildViewerTree(small, kind, TreeConfig::Viewer);
    const bool trilinear = kind == ViewerTree::Trilinear;
    check(tree.nodes > 1 && tree.variants.size() == 3, name + "three branch criteria");
    check(variant(tree, "hypervolume").viewerDefault && !variant(tree, "volume").viewerDefault,
          name + "the viewer default is hypervolume");
    check(tree.field.size() == small->density.size() &&
              tree.field.front() == (trilinear ? std::round(small->density.front()) : small->density.front()),
          name + "only the trilinear viewer rounds the analysis field");
    for (const auto &v : tree.variants) {
      check(v.formsHierarchy == trilinear, name + "criteria form branches only in the trilinear tree");
      const auto shown = v.representatives(3);
      std::size_t visible = 0;
      for (unsigned b = 0; b < shown.size(); ++b) visible += shown[b] == b;
      check(visible >= 1 && visible <= 4 && v.support.branchOfSample.size() == small->density.size(),
            name + "at most three branches besides the trunk");
      auto opened = v.representatives(0);
      unsigned trunk = 0;
      for (unsigned b = 0; b < v.support.parent.size(); ++b)
        if (v.support.parent[b] < 0) trunk = b;
      const auto revealed = v.expand(opened, trunk, 2);
      check(!revealed.empty() && revealed.size() <= 2 && opened[revealed[0]] == revealed[0],
            name + "expanding the trunk reveals children");
    }
    bool verified = true;
    try { verifySelections(tree, 64); } catch (const std::exception &e) { verified = false; std::cerr << e.what() << '\n'; }
    check(verified, name + "selections equal the ones of the viewer");
    // Criteria can be restricted (the test set skips persistence); the rest is built exactly as before.
    const auto two = buildViewerTree(small, kind, TreeConfig::Viewer, {}, {"hypervolume", "volume"});
    bool onlyTwo = two.variants.size() == 2;
    for (const auto &v : two.variants) onlyTwo = onlyTwo && v.criterion != "persistence";
    check(onlyTwo && variant(two, "hypervolume").viewerDefault, name + "criteria can be restricted to hypervolume and volume");
    check(variant(two, "volume").measure == variant(tree, "volume").measure &&
              variant(two, "volume").support.branchOfSample == variant(tree, "volume").support.branchOfSample,
          name + "a restricted build gives the same volume variant");
    bool rejected = true;
    for (const auto &bad : std::vector<std::vector<std::string>>{{"hypervolume", "area"}, {"volume"}}) {
      try { buildViewerTree(small, kind, TreeConfig::Viewer, {}, bad); rejected = false; } catch (const std::invalid_argument &) {}
    }
    check(rejected, name + "unknown criteria and a list without the viewer default are rejected");
    const auto controlled = buildViewerTree(small, kind, TreeConfig::Controlled);
    check(controlled.variants.size() == 1 && controlled.prePruningHu == 0 &&
              controlled.field.front() == std::round(small->density.front()),
          name + "controlled: one persistence hierarchy on the rounded field without pre-pruning");
  }

  const auto large = field({41, 40, 40}, false);
  const auto pruned = buildViewerTree(large, ViewerTree::Split, TreeConfig::Viewer);
  const auto full = buildViewerTree(large, ViewerTree::Split, TreeConfig::Controlled);
  check(pruned.prePruningHu == 20 && full.prePruningHu == 0 && pruned.nodes < full.nodes,
        "the viewer split tree is pre-pruned at 20 HU");
  check(buildViewerTree(large, ViewerTree::ContourPL, TreeConfig::Viewer).prePruningHu == 0,
        "the PL contour tree is not pre-pruned");

  // Boxes come from the CT alone: the in-plane body box, cut into overlapping slabs.
  const glm::ivec3 d{10, 12, 200};
  std::vector<float> hu(std::size_t(d.x) * d.y * d.z, -1000.f);
  for (int z = 0; z < d.z; ++z)
    for (int y = 2; y < 9; ++y)
      for (int x = 1; x < 6; ++x) hu[(z * d.y + y) * d.x + x] = 40;
  const auto one = analysisBoxes(hu, d, hu.size());
  check(one.size() == 1 && one[0].low == glm::ivec3(1, 2, 0) && one[0].high == glm::ivec3(6, 9, 200),
        "a small CT is one body box over every slice");
  const std::size_t budget = 35 * 80; // 80 slices of the 5 x 7 body box.
  const auto slabs = analysisBoxes(hu, d, budget);
  bool fits = slabs.size() > 1 && slabs.front().low.z == 0 && slabs.back().high.z == d.z;
  for (unsigned i = 0; i < slabs.size(); ++i) {
    const auto size = slabs[i].high - slabs[i].low;
    fits = fits && std::size_t(size.x) * size.y * size.z <= budget;
    if (i) fits = fits && slabs[i - 1].high.z - slabs[i].low.z >= 40;
  }
  check(fits, "slabs respect the budget, cover every slice and overlap by half");
  std::vector<unsigned> column;
  for (int z = 0; z < 100; ++z) column.push_back((z * d.y + 3) * d.x + 3);
  check(insideFraction(column, d, VolumeBox{{0, 0, 0}, {10, 12, 80}}) == .8, "fraction of a structure inside a box");

  // A box that holds every reference structure, from the masks (not from the CT).
  check(!sampleBounds({}, d), "no samples, no bounds");
  const auto first = sampleBounds(column, d); // x = 3, y = 3, z = 0..99
  check(first && first->low == glm::ivec3(3, 3, 0) && first->high == glm::ivec3(4, 4, 100),
        "tight bounds of a structure, upper bound exclusive");
  const std::vector<unsigned> corner{(150 * d.y + 8) * d.x + 1, (160 * d.y + 11) * d.x + 9};
  const auto second = sampleBounds(corner, d);
  const auto hull = unionOf(*first, *second);
  check(hull.low == glm::ivec3(1, 3, 0) && hull.high == glm::ivec3(10, 12, 161),
        "the union of two boxes contains both");
  check(insideFraction(column, d, hull) == 1 && insideFraction(corner, d, hull) == 1,
        "every structure lies fully inside the union box");

  if (failures) return 1;
  std::cout << "PASS viewer trees: configuration, criteria, expansion, selection fidelity\n";
  return 0;
}
