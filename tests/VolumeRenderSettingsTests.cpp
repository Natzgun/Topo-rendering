#include "topology/graphics/VolumeRenderSettings.hpp"
#include <iostream>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
} // namespace

int main() {
  const auto balanced = VolumeRenderSettings::anatomical();
  require(balanced.shading && balanced.smoothNormals &&
              balanced.linearCompositing && balanced.stepVoxels == .5f &&
              !balanced.shadows && !balanced.ambientOcclusion,
          "Default appearance must retain smooth lighting without secondary rays");
  auto detailed = VolumeRenderSettings::detailed();
  require(detailed.stepVoxels == .25f && detailed.shadows &&
              detailed.ambientOcclusion,
          "Detailed lighting must remain available as an explicit choice");
  detailed.contextOpacity = .3f;
  detailed.revealFocus = true;
  detailed.focusTransmittance = .8f;
  const auto preview = detailed.forInteraction();
  require(preview.stepVoxels == 1 && !preview.shadows &&
              !preview.ambientOcclusion && preview.smoothNormals &&
              preview.linearCompositing && preview.smoothMask,
          "Interaction must reduce ray cost while retaining smooth appearance");
  require(preview.contextOpacity == detailed.contextOpacity &&
              preview.revealFocus == detailed.revealFocus &&
              preview.focusTransmittance == detailed.focusTransmittance,
          "Interaction must not reset focus visibility settings");
  require(detailed.stepVoxels == .25f && detailed.shadows &&
              detailed.ambientOcclusion,
          "Preview derivation must not overwrite stationary quality settings");
  detailed.adaptiveQuality = false;
  const auto fixed = detailed.forInteraction();
  require(fixed.stepVoxels == detailed.stepVoxels &&
              fixed.shadows == detailed.shadows &&
              fixed.ambientOcclusion == detailed.ambientOcclusion,
          "Disabling adaptation must preserve explicitly requested quality");
  std::cout << "PASS balanced appearance and non-destructive interaction quality\n";
}
