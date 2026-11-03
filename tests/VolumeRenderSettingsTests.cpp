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
  detailed.desaturateContext = false;
  detailed.revealFocus = true;
  detailed.focusTransmittance = .8f;
  const auto preview = detailed.forInteraction();
  require(preview.stepVoxels == 1 && !preview.shadows &&
              !preview.ambientOcclusion && preview.smoothNormals &&
              preview.linearCompositing && preview.smoothMask,
          "Interaction must reduce ray cost while retaining smooth appearance");
  require(preview.contextOpacity == detailed.contextOpacity &&
              preview.desaturateContext == detailed.desaturateContext &&
              preview.revealFocus == detailed.revealFocus &&
              preview.focusTransmittance == detailed.focusTransmittance,
          "Interaction must not reset focus visibility settings");
  const auto basic = VolumeRenderSettings{}.withSelectionFrom(detailed);
  const auto anatomical = balanced.withSelectionFrom(detailed);
  require(basic.contextOpacity == .3f && !basic.desaturateContext &&
              basic.revealFocus && basic.focusTransmittance == .8f &&
              !basic.smoothNormals && !basic.shadows &&
              anatomical.smoothNormals && anatomical.linearCompositing &&
              anatomical.contextOpacity == .3f && anatomical.revealFocus,
          "Quality presets must preserve selection controls, not old quality");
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
