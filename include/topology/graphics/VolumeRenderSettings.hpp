#pragma once
#include <algorithm>

namespace topology {
struct VolumeRenderSettings {
  bool shading = true, jitter = true, smoothMask = true;
  // Fraction of the smallest physical voxel spacing, not index-space distance.
  float stepVoxels = 0.5f;
  // Display-only controls. No CT, segmentation or scalar topology is modified.
  float contextOpacity = 1.f;
  bool desaturateContext = true;
  // Show only user-coloured regions (branch TF or persistent material) plus the selection.
  bool coloredOnly = false;
  // Axial slice only: show the analysis field (denoised) instead of the original HU.
  // Equal to the original slice when no separate analysis field was uploaded.
  bool sliceAnalysisField = false;
  bool nodeHighlight = false;
  bool revealFocus = false, shadows = false;
  float focusTransmittance = 0.65f;
  float shadowDistanceMm = 30.f, shadowStrength = 0.65f;
  float ambient = 0.35f;
  bool smoothNormals = false, ambientOcclusion = false,
       linearCompositing = false;
  float normalRadiusMm = 1.5f, aoDistanceMm = 4.f, aoStrength = 0.35f;
  bool adaptiveQuality = true;
  bool referenceSlice = false; // Render original grayscale without selection or annotations.
  bool focusAtMaskEntry = false; // Categorical support, even if its first sample is transparent.

  VolumeRenderSettings withSelectionFrom(const VolumeRenderSettings &other) const {
    auto settings = *this;
    settings.contextOpacity = other.contextOpacity;
    settings.desaturateContext = other.desaturateContext;
    settings.coloredOnly = other.coloredOnly;
    settings.sliceAnalysisField = other.sliceAnalysisField;
    settings.revealFocus = other.revealFocus;
    settings.focusAtMaskEntry = other.focusAtMaskEntry;
    settings.focusTransmittance = other.focusTransmittance;
    return settings;
  }

  // Interactive default: smooth local lighting without secondary-ray effects.
  static VolumeRenderSettings anatomical() {
    VolumeRenderSettings settings;
    settings.smoothNormals = settings.linearCompositing = true;
    settings.ambient = 0.5f;
    settings.shadowStrength = 0.4f;
    settings.shadowDistanceMm = 20.f;
    return settings;
  }
  static VolumeRenderSettings detailed() {
    auto settings = anatomical();
    settings.stepVoxels = 0.25f;
    settings.shadows = settings.ambientOcclusion = true;
    return settings;
  }
  VolumeRenderSettings forInteraction() const {
    auto settings = *this;
    if (adaptiveQuality) {
      settings.stepVoxels = std::max(1.f, stepVoxels);
      settings.shadows = settings.ambientOcclusion = false;
    }
    return settings;
  }
};
} // namespace topology
