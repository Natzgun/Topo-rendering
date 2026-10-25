#pragma once
#include "topology/medical/Volume.hpp"

namespace topology {
// Synthetic scalar field, not a patient scan. Two minima join at 60 HU.
OrganVolume makeIntensityExample();
struct SublevelState {
  unsigned voxels = 0, components = 0;
};
SublevelState sublevelState(const OrganVolume &volume, float threshold);
} // namespace topology
