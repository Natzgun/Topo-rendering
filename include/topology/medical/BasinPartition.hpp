#pragma once

#include "topology/medical/ResearchSeries.hpp"
#include <array>

namespace topology {

// Returns a filled ROI with the physical gradient in scalar and the unmodified
// source signal in density. The Gaussian and differences use the source halo.
OrganVolume researchEdgeField(const ResearchSeries &series, const VolumeBox &box,
                              const ResearchNormalization &normalization, double sigmaMm = 1);

struct BasinRegion {
  unsigned minimumSourceId;
  float minimumValue;
  unsigned begin, end; // Half-open span in BasinPartition::members.
  int bestSourceSlice;
  double volumeMm3;
};
struct BasinContact {
  unsigned a, b; // Dense region indices, sorted by minimum source ID.
  double areaMm2 = 0;
  int bestSourceSlice = 0;
  std::vector<std::array<unsigned, 2>> faces; // One source-ID pair per face.
};
struct BasinPartition {
  glm::ivec3 dimensions{}, offset{};
  double q = 0, threshold = 0;
  bool zeroPercentileRange = false, constantField = false;
  std::vector<unsigned> owner, members; // Owner per ROI voxel; members are ROI IDs.
  std::vector<BasinRegion> regions;
  std::vector<BasinContact> contacts;
};

bool basinBackendAvailable();
// Computes 3D PL minimum basins. q=0 bypasses simplification. A constant
// input is returned as an abstention with no selectable owners.
BasinPartition minimumBasins(const OrganVolume &edgeField, double q);

struct BasinLeak {
  std::size_t step; // First sampled level where both marks share an owner.
  std::vector<unsigned> added, lost; // ROI IDs; empty at the initial level.
};
// Levels must use the same source ROI and increase strictly in q. No result
// means the marked negative point never entered the positive basin.
std::optional<BasinLeak> firstMarkedBasinLeak(const std::vector<BasinPartition> &levels,
                                             unsigned positive, unsigned negative);

} // namespace topology
