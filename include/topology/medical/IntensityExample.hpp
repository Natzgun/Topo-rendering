#pragma once
#include "topology/geometry/Surface.hpp"
#include "topology/medical/Volume.hpp"
#include "topology/topology/Graph.hpp"

namespace topology {
// Synthetic scalar field, not a patient scan. Two minima join at 60 HU.
OrganVolume makeIntensityExample();
Graph intensityExampleTree(const OrganVolume &volume);
struct SublevelState {
  unsigned voxels = 0, components = 0;
};
SublevelState sublevelState(const OrganVolume &volume, float threshold);

// HU of every voxel on the x line at (y, z); outside the domain it reads as
// the field maximum, like the exterior used by intensityExampleTree.
std::vector<float> intensityProfile(const OrganVolume &volume, int y, int z);

// One slice drawn as a landscape whose height is HU. A horizontal cut at
// height(t) is the isocontour HU = t of that slice, as the cut y = t is the
// level set of the torus. Vertex i shows voxel voxels[i].
struct IntensityTerrain {
  SurfaceMesh mesh;
  std::vector<unsigned> voxels;
  float minimumHu = 0, maximumHu = 1;
  float height(float hu) const;
};
IntensityTerrain intensityTerrain(const OrganVolume &volume, int slice);

// What the sweep HU <= t means at each stage of the synthetic example.
struct HuLessonStep {
  float from;
  unsigned components;
  const char *title, *body;
};
const HuLessonStep &huLessonStep(float threshold);
} // namespace topology
