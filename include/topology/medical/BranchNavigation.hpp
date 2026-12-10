#pragma once
// Navigation helpers for the contour-tree viewer (WP5 of docs/plan-implementacion.md).
#include "topology/medical/ResearchSeries.hpp"
#include "topology/medical/TrilinearExploration.hpp"
#include <filesystem>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace topology {

// The root branch (parent < 0) spans the whole value range: air, fat and soft
// tissue. It is context, never a structure candidate.
bool isContextBranch(const ContourBranches &hierarchy, unsigned branch);
// Value range [low, high] covered by the trunk (both end nodes of the root branch).
std::pair<double, double> contextValueRange(const TrilinearContourTree &tree, const ContourBranches &hierarchy);
double criticalValue(const TrilinearCriticalValue &value);

// TTK graphs (merge, split, PL contour tree): the trunk is every node (critical
// points and superarc-region nodes) on the path between the global minimum and the
// global maximum critical point. Selecting it would select most of the volume.
std::vector<uint8_t> graphTrunk(const Graph &graph);
std::pair<double, double> graphTrunkRange(const Graph &graph, const std::vector<uint8_t> &trunk);

// Top-k displayed representatives (representative[b] == b) other than the trunk,
// ranked by the criterion's measure (descending; ties by branch ID). Same
// definition as the batch recall@k of topology_eval.
std::vector<unsigned> suggestBranches(const TrilinearExploration &exploration,
                                      const std::vector<unsigned> &representative,
                                      TrilinearBranchCriterion ranking, unsigned k);

// Display grouping with a budget of M visible non-trunk branches, ranked by the
// criterion's subtree measure (volume or hypervolume rather than persistence, which
// buries organs in the trunk). Every visible branch keeps its parent visible.
std::vector<unsigned> budgetRepresentatives(const TrilinearExploration &exploration,
                                            TrilinearBranchCriterion criterion, unsigned visibleBranches);
// Per-branch subtree measure of a trilinear hierarchy under one criterion.
std::vector<double> trilinearMeasure(const TrilinearExploration &exploration, TrilinearBranchCriterion criterion);
// Local drill-down: makes the k largest hidden children of `branch` visible (each with
// its own descendants still grouped under it). Returns the revealed branches.
std::vector<unsigned> expandBranch(const TrilinearExploration &exploration, std::vector<unsigned> &representative,
                                   unsigned branch, TrilinearBranchCriterion criterion, unsigned k);

// Generic forms over any branch hierarchy with a per-branch subtree measure.
std::vector<unsigned> budgetRepresentatives(const ContourBranches &hierarchy, const std::vector<double> &measure,
                                            unsigned visibleBranches);
std::vector<unsigned> expandBranch(const ContourBranches &hierarchy, const std::vector<double> &measure,
                                   std::vector<unsigned> &representative, unsigned branch, unsigned k);

// TTK trees (merge, split, PL contour tree) as a branch hierarchy: critical points are
// nodes, superarcs are edges; subtree volume counts the samples of its regions.
struct GraphBranchModel {
  Graph critical;
  std::vector<int> criticalOf, edgeOf; // TTK node -> critical node / superarc edge (-1 otherwise).
  std::vector<unsigned> ttkOfCritical;  // Critical node -> TTK node.
  std::shared_ptr<ContourBranches> branches;
  std::vector<unsigned> branchOf;      // TTK node -> branch.
  std::vector<double> subtreeVolume;   // Samples per branch subtree.
  // |sum over the subtree of (f - saddle)|: contrast-weighted size, as the trilinear default.
  std::vector<double> subtreeHypervolume;
};
// values: the scalar the tree was built on (organ scalar); hypervolume stays empty without it.
GraphBranchModel graphBranchModel(const Graph &ttk, const std::vector<float> *values = nullptr);
// Sorted samples of every TTK node whose branch is grouped under `representative`.
std::vector<unsigned> groupMembers(const Graph &ttk, const GraphBranchModel &model,
                                   const std::vector<unsigned> &representative, unsigned group);

// One ownership view shared by the four viewer trees, so that block and subtree
// selections are defined once for navigation and evaluation.
struct BranchSupport {
  std::vector<unsigned> branchOfSample; // Analysis-box sample (x fastest) -> owning branch.
  std::vector<int> parent;              // Per branch, -1 for the trunk. Parents follow children.
};
// TTK trees. `samples` is the box size; every sample must have exactly one owner.
BranchSupport branchSupport(const Graph &ttk, const GraphBranchModel &model, std::size_t samples);
BranchSupport branchSupport(const TrilinearExploration &exploration);
// Sorted samples the viewer colours for the displayed branch `group`.
std::vector<unsigned> blockSamples(const BranchSupport &support, const std::vector<unsigned> &representative,
                                   unsigned group);
// Sorted samples of `branch` and all its descendants.
std::vector<unsigned> subtreeSamples(const BranchSupport &support, unsigned branch);

// Ribbon width in pixels, linear in log(subtree volume) between the smallest and
// largest displayed volume; clamped to [minWidth, maxWidth].
float branchRibbonWidth(long double volume, long double minVolume, long double maxVolume,
                        float minWidth = 2.f, float maxWidth = 10.f);

// Analysis-box sample indices (x fastest) -> sorted source CT IDs.
std::vector<unsigned> boxToSourceIds(const std::vector<unsigned> &boxIds, glm::ivec3 boxDimensions,
                                     glm::ivec3 offset, glm::ivec3 sourceDimensions);

struct SubtreeExportIdentity {
  std::string ctFile, ctSha256, analysisField, criterion;
  unsigned branch = 0;
  bool includeDescendants = true;
  glm::ivec3 boxOffset{0}, boxDimensions{0};
};
struct SubtreeExport {
  std::filesystem::path mask, manifest;
  std::size_t voxels = 0;
};
// Writes <path> (.nii.gz on the source grid) and <path stem>.json with the identity.
SubtreeExport exportSubtreeMask(const ResearchSeries &series, const std::vector<unsigned> &sourceIds,
                                const std::filesystem::path &path, const SubtreeExportIdentity &identity);

} // namespace topology
