#pragma once
#include "topology/medical/TrilinearCancellation.hpp"
#include "topology/medical/TrilinearTubeRadius.hpp"
#include <optional>

namespace topology {
struct TrilinearCancellationConstruction {
  TrilinearCancellationPaths paths;
  TrilinearTubeRadii radii;
  std::optional<TrilinearCancellationOperation> operation;
  bool flattening = false;
  std::string reason;
};
// Generate, rather than accept supplied pt/rt/ft tables. An absent operation
// means unfinished/unsupported geometry or an exhausted budget; never silently
// substitute flattening for a failed computation. Obstructed CHILD paths still
// require the separate scalar-truncation operation and are explicitly refused.
// Geometry remains a best-effort discretization, not a general topology proof.
TrilinearCancellationConstruction trilinearConstructCancellation(
    const TrilinearContourTree &tree, const ContourBranches &hierarchy, unsigned branch,
    const TrilinearPathOptions &pathOptions = {}, const TrilinearRadiusOptions &radiusOptions = {});
} // namespace topology
