#pragma once
#include "topology/medical/TrilinearCancellationPaths.hpp"

namespace topology {
struct TrilinearRadiusOptions {
  double maximumMm = 8, toleranceMm = .02;
  unsigned subdivisionDepth = 8;
  std::size_t maxQueries = 200000;
  TrilinearBuildOptions build;
};
struct TrilinearTubeRadii {
  double baseMm = 0;
  std::vector<double> childMm, parentMm;
  std::size_t queries = 0;
  bool budgetExceeded = false;
  bool interpolatedIntervalsSafe = false;
};
// Conservative IV radii. The saddle ball and every tabulated ball exclude all
// original continuous zones other than the child and parent. Axis-aligned
// subboxes stay inside a native trilinear cell; their corner regions span a
// subtree of the ORIGINAL contour tree (not an anatomical segmentation).
// Ambiguous boxes are subdivided, then treated as obstacles, never declared
// empty from nearest-voxel labels. The patient metric includes anisotropy/shear.
// Radius tapers in scalar progress to zero at each path tip. Endpoint radii are
// reduced further until a safe enclosing ball certifies each linearly
// interpolated center/radius interval; failure remains explicit.
// Returned zero radius/budget flag is not authority to report smooth cancellation.
TrilinearTubeRadii trilinearTubeRadii(const TrilinearContourTree &tree,
    const ContourBranches &hierarchy, const TrilinearCancellationPaths &paths,
    const TrilinearRadiusOptions &options = {});
} // namespace topology
