#pragma once
#include "topology/medical/TrilinearExploration.hpp"
#include "topology/graphics/BranchTransfer.hpp"
#include "topology/medical/TrilinearCancellation.hpp"

namespace topology {
struct TrilinearMaterialSample {
  ContourRegion region;
  TrilinearRational hu = 0;
  double displayValue = 0, cancellationBlend = 0;
  int cancellationTube = -1;
  int branch = -1, representative = -1, transferSource = -1;
  glm::vec4 optical{0}; // RGB and extinction in mm^-1, not per-step alpha.
};
// CPU stage-5 reference: exact classification precedes floating optical lookup.
// The source, hierarchy and transfer objects are borrowed and never modified.
TrilinearMaterialSample trilinearMaterialSample(const TrilinearContourTree &tree,
    const TrilinearExploration &exploration, const BranchTransfer &transfer,
    const TransferFunction &global, glm::dvec3 indexPosition, double centerHu, double widthHu,
    const TrilinearCancellation *cancellation = nullptr);
struct TrilinearRaySettings {
  double centerHu = 40, widthHu = 400, stepMm = 1, opacityScale = 1;
  double pickAlpha = .01;
  double phase = .5, contextOpacity = 1, focusTransmittance = .65;
  int selectedBranch = -1;
  // Optional original-ID mask overrides selectedBranch; borrowed for this ray.
  // An all-zero mask disables focus, matching an empty interactive selection.
  const std::vector<uint8_t> *selectedBranches = nullptr;
  bool revealFocus = false, band = false;
  double bandCenterHu = 0, bandWidthHu = 0;
  std::size_t maxSamples = 100000;
  const TrilinearCancellation *cancellation = nullptr;
};
struct TrilinearRayResult {
  glm::dvec4 premultiplied{0};
  double distanceMm = 0, transmittance = 1;
  int firstBranch = -1;
  double firstFocusTransmittance = -1, foregroundScale = 1;
  std::size_t samples = 0;
};
// Forward ray in native index coordinates; clip to [0, dimensions-1], not the
// half-voxel padded display box. No early termination in this reference.
TrilinearRayResult trilinearRay(const TrilinearContourTree &tree,
    const TrilinearExploration &exploration, const BranchTransfer &transfer,
    const TransferFunction &global, glm::dvec3 origin, glm::dvec3 direction,
    const TrilinearRaySettings &settings = {}, const TrilinearBuildOptions &options = {});
} // namespace topology
