#pragma once
// The four medical trees of the viewer, built without UI for evaluation
// (docs/plan-pruebas.md).
#include "topology/medical/BranchNavigation.hpp"
#include "topology/medical/Volume.hpp"
#include "topology/medical/VolumeTopology.hpp"
#include <cstddef>
#include <filesystem>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace topology {

enum class ViewerTree { Trilinear, ContourPL, Join, Split };
// Same names as --medical-mode.
const char *viewerTreeKey(ViewerTree tree);
ViewerTree viewerTreeFromKey(const std::string &key);

// Viewer: each tree as the viewer builds it. Controlled: persistence branches on
// the same 1 HU field without pre-pruning, ranked by hypervolume.
enum class TreeConfig { Viewer, Controlled };

// "Automatic detail" of the viewer's merge and split trees.
double automaticPrePruningHu(std::size_t samples);

struct TreeVariant {
  std::string criterion;       // persistence | volume | hypervolume
  bool viewerDefault = false;
  bool formsHierarchy = false; // True when the criterion forms the branches, false when it only ranks them.
  BranchSupport support;
  std::shared_ptr<const ContourBranches> hierarchy;
  std::vector<double> measure; // Per-branch subtree measure that ranks visible branches.
  std::shared_ptr<const TrilinearExploration> exploration; // Trilinear only.
  std::vector<unsigned> representatives(unsigned visibleBranches) const;
  std::vector<unsigned> expand(std::vector<unsigned> &representative, unsigned branch, unsigned k) const;
};

struct EvaluationTree {
  ViewerTree kind = ViewerTree::Trilinear;
  std::vector<float> field; // The analysis field the tree was built on (box samples).
  std::size_t nodes = 0;
  double prePruningHu = 0;
  std::string cache = "off"; // off | hit | built, or why the tree could not be persisted.
  std::vector<TreeVariant> variants;
  // Owners of the borrowed data behind the variants.
  std::shared_ptr<const MedicalVolume> source;
  std::shared_ptr<const TrilinearContourTree> trilinear;
  std::shared_ptr<const Graph> graph;
  std::shared_ptr<const GraphBranchModel> model;
};
// `box` holds the analysis field in density; analysisField is non-empty when denoised.
// A non-empty cacheDirectory persists the tree itself (not the branch metrics).
// `criteria` restricts the branch criteria that are built (empty: hypervolume, volume and persistence).
// The list must contain hypervolume, the viewer default, and only known names; otherwise it throws.
EvaluationTree buildViewerTree(std::shared_ptr<const MedicalVolume> box, ViewerTree tree, TreeConfig config,
                               const std::filesystem::path &cacheDirectory = {},
                               const std::vector<std::string> &criteria = {});
// Test 0 on a real box: for up to `limit` displayed branches per variant, the
// scored block and subtree equal the viewer's colouring and export selections.
// Throws on the first difference.
void verifySelections(const EvaluationTree &tree, unsigned limit);

// Analysis boxes from the CT alone (no reference mask): the in-plane bounding box
// of samples above -500 HU over every slice, cut into half-overlapping z slabs
// when it exceeds maxSamples.
std::vector<VolumeBox> analysisBoxes(const std::vector<float> &rawHu, glm::ivec3 dimensions, std::size_t maxSamples);
// Tight box (upper bound exclusive) around a set of samples; none when it is empty.
std::optional<VolumeBox> sampleBounds(const std::vector<unsigned> &sourceIds, glm::ivec3 dimensions);
// Smallest box that contains both.
VolumeBox unionOf(const VolumeBox &a, const VolumeBox &b);
// Fraction of the sorted source samples that lie inside the box.
double insideFraction(const std::vector<unsigned> &sourceIds, glm::ivec3 dimensions, const VolumeBox &box);

} // namespace topology
