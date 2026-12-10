#pragma once
#include "topology/medical/TrilinearContourTree.hpp"
#include "topology/medical/ContourBranches.hpp"

namespace topology {
enum class TrilinearBranchCriterion { Persistence, SampleSupportVolume, SampleSupportHypervolume };
struct TrilinearBranchMeasures {
  long double persistenceHu = 0;
  long double ownVolumeMm3 = 0, subtreeVolumeMm3 = 0;
  long double ownHypervolumeHuMm3 = 0, subtreeHypervolumeHuMm3 = 0;
};
// Graph heights are display ranks, not HU or topology predicates. Branch pruning
// uses a separate exact node-value comparator, including above 2^24 events.
Graph trilinearOrderingGraph(const TrilinearContourTree &tree);
struct TrilinearExploration {
  // Construction is separate from representatives(). Geometric construction
  // uses directional support costs: V or |sum(w*HU)-attachmentHU*V|.
  // These are Riemann estimates without a continuous-geometry error bound.
  TrilinearBranchCriterion constructionCriterion;
  ContourBranches hierarchy;
  std::vector<TrilinearBranchMeasures> measures;
  std::vector<unsigned> nativeBranch;
  long double domainVolumeMm3 = 0;
  // Volumes use clipped native dual-cell support, not exact continuous branch
  // geometry. Hypervolume is sum(weight*abs(HU-branchAttachmentHU)).
  // The work budget counts ancestor visits in the reference path and native
  // samples in the production O(N log B) subtree-aggregation path.
  TrilinearExploration(const TrilinearContourTree &tree, const MedicalVolume &source,
      std::size_t maxAncestorAccumulations = 1000000,
      const TrilinearBuildOptions &options = {},
      TrilinearBranchCriterion construction = TrilinearBranchCriterion::Persistence);
  std::vector<unsigned> representatives(TrilinearBranchCriterion criterion,
                                        long double threshold) const;
  unsigned parentOrSelf(unsigned branch) const;
  std::vector<unsigned> selectNative(unsigned branch, bool includeDescendants = true) const;
private:
  struct Metric; // Exact height ranks and memoized metrics, construction only.
  TrilinearExploration(const TrilinearContourTree &tree, const MedicalVolume &source,
      std::size_t maxAncestorAccumulations, const TrilinearBuildOptions &options,
      TrilinearBranchCriterion construction, Metric &&metric);
};
} // namespace topology
