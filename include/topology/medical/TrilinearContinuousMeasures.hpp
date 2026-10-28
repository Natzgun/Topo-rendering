#pragma once
#include "topology/medical/TrilinearExploration.hpp"

namespace topology {
struct TrilinearVolumeBounds { TrilinearRational lower = 0, upper = 0; };
struct TrilinearHypervolumeBounds { TrilinearCriticalValue lower, upper; };
struct TrilinearContinuousBranchMeasure {
  TrilinearVolumeBounds ownVolume, subtreeVolume; // Exact mm^3 rational bounds.
  TrilinearHypervolumeBounds ownHypervolume, subtreeHypervolume; // Exact HU*mm^3 bounds.
};
struct TrilinearMeasureLimits {
  std::size_t maxBoxes = 4096, maxPointQueries = 256, maxAncestorUpdates = 1000000;
  unsigned maxDepth = 24;
  TrilinearRational targetUnresolvedMm3 = 0;
};
struct TrilinearContinuousMeasures {
  std::vector<TrilinearContinuousBranchMeasure> branches;
  TrilinearRational domainVolumeMm3 = 0, unresolvedVolumeMm3 = 0;
  std::size_t visitedBoxes = 0, pointQueries = 0;
  bool converged = false;
};
// Adaptive exact boxes: accepted interiors contain no critical height, hence
// belong to one arc/branch (or are constant). Unclassified volume remains an
// explicit upper-bound uncertainty, never silently discarded or sample-counted.
TrilinearContinuousMeasures trilinearContinuousMeasures(const TrilinearContourTree &tree,
    const TrilinearExploration &exploration, const MedicalVolume &source,
    const TrilinearMeasureLimits &limits = {});
enum class TrilinearContinuousCriterion { Volume, Hypervolume };
// Hide only branches whose entire inclusive upper bound is below threshold.
// Uncertain/significant descendants retain all their ancestors for display.
std::vector<unsigned> trilinearContinuousRepresentatives(const TrilinearExploration &exploration,
    const TrilinearContinuousMeasures &measures, TrilinearContinuousCriterion criterion,
    const TrilinearRational &threshold);
} // namespace topology
