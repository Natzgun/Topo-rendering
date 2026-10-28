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
// Graph heights are exact-order ranks ONLY for combinatorial pruning/display
// connectivity. They are not HU and must not be used as TF input/axis labels.
Graph trilinearOrderingGraph(const TrilinearContourTree &tree);
struct TrilinearExploration {
  ContourBranches hierarchy;
  std::vector<TrilinearBranchMeasures> measures;
  std::vector<unsigned> nativeBranch;
  long double domainVolumeMm3 = 0;
  // Volumes use clipped native dual-cell support, not exact continuous branch
  // geometry. Hypervolume is sum(weight*abs(HU-branchAttachmentHU)).
  TrilinearExploration(const TrilinearContourTree &tree, const MedicalVolume &source,
      std::size_t maxAncestorAccumulations = 1000000);
  std::vector<unsigned> representatives(TrilinearBranchCriterion criterion,
                                        long double threshold) const;
  unsigned parentOrSelf(unsigned branch) const;
  std::vector<unsigned> selectNative(unsigned branch, bool includeDescendants = true) const;
};
} // namespace topology
