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
  // Optional continuous PL lookup data; IDs address values and vertexRegions.
  glm::ivec3 dimensions{};
  std::vector<int> corners, centers;
  std::vector<float> values;
  std::vector<ContourRegion> vertexRegions;
  struct Sample {
    ContourRegion region;
    float value = 0;
  };
  // Crop-index coordinates (integer positions are native centers).
  // CPU reference, O(graph size) per query; not a production ray marcher.
  Sample sample(glm::vec3 position) const;
  struct Interpolated {
    int low = -1, high = -1;
    float value = 0;
  };
  // Constant-time spatial lookup, shared by the reference and branch
  // classifier.
  Interpolated interpolate(glm::vec3 position) const;
};

// Uses the same PL tetrahedral model and tunnel guard as volumeContourTree.
// The caller must have set volume.scalar to the specified field.
ContourSegmentation volumeContourSegmentation(const OrganVolume &volume,
                                              ScalarField field,
                                              bool retainSamples = false);
} // namespace topology
