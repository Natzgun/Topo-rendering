#pragma once
#include "topology/medical/TrilinearNodeLocation.hpp"
#include "topology/medical/ContourBranches.hpp"

namespace topology {
enum class TrilinearPathStop { Stationary, Obstacle, Budget, UnresolvedSeed };
struct TrilinearPathPoint {
  glm::dvec3 indexPosition{0}, positionMm{0};
  double originalHu = 0;
};
struct TrilinearCancellationPath {
  unsigned zone = 0;
  std::vector<TrilinearPathPoint> points;
  TrilinearPathStop stop = TrilinearPathStop::UnresolvedSeed;
};
struct TrilinearPathOptions {
  double stepMm = .25, minimumStepMm = 1e-7;
  std::size_t maxSteps = 4096, maxQueries = 100000;
  TrilinearBuildOptions build;
};
struct TrilinearCancellationPaths {
  TrilinearNodeLocation saddle;
  TrilinearCancellationPath child, parent;
  std::size_t queries = 0;
};
// IV's ORIGINAL-field paths, before scale/bias or gradient reversal. Both
// depart toward the cancelled extremum's scalar direction. Cellwise physical
// steepest directions use the patient metric (including shear); adaptive
// steps cannot cross a cell boundary. Exact rational Bernstein tests certify
// monotonicity of every accepted straight segment, not just its endpoints.
// A small deterministic directional launch is required at a zero gradient.
// This constructs paths only: no claim of radii or completed 3D cancellation.
TrilinearCancellationPaths trilinearCancellationPaths(const TrilinearContourTree &tree,
    const ContourBranches &hierarchy, unsigned branch, const TrilinearPathOptions &options = {});
} // namespace topology
