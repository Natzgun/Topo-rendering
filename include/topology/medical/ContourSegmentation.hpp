#pragma once
#include "topology/medical/Volume.hpp"
#include "topology/topology/Graph.hpp"

namespace topology {
struct ContourRegion {
  enum class Kind { Outside, Node, Arc };
  Kind kind = Kind::Outside;
  unsigned index = 0; // Index is meaningful only for Node or Arc.
};

// A partition of native voxel centers, not a classifier for interpolated
// samples. Critical plateaus belong to nodes; regular centers belong to open
// arcs.
struct ContourSegmentation {
  Graph graph;
  ScalarField field = ScalarField::Hounsfield;
  std::vector<ContourRegion>
      voxelRegions; // Crop IDs; outside mask stays Outside.
  std::vector<std::vector<unsigned>> nodeVoxels, arcVoxels;
};

// Uses the same PL tetrahedral model and tunnel guard as volumeContourTree.
// The caller must have set volume.scalar to the specified field.
ContourSegmentation volumeContourSegmentation(const OrganVolume &volume,
                                              ScalarField field);
} // namespace topology
