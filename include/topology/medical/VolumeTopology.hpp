#pragma once
#include "topology/medical/Volume.hpp"
#include "topology/topology/Graph.hpp"
#include "topology/medical/ContourSegmentation.hpp"

namespace topology {
// Memberships are crop indices; sourceIds maps them back to the original CT.
// Mapper and merge/split use native voxels and face (6-neighbor) connectivity.
Graph volumeMapper(const OrganVolume &volume, int intervals, float overlap);
// A finite-band adjacency approximation, NOT a continuous PL Reeb solver.
Graph volumeBandGraph(const OrganVolume &volume, int intervals);
// Exact component merge forest of the discrete sublevel/superlevel filtration.
// Equal-valued vertices are processed simultaneously, without artificial tie
// saddles.
Graph volumeMergeTree(const OrganVolume &volume, bool descending = false);
// Continuous PL field on tetrahedralized voxel cubes, with native center
// samples. Refuses domains with nonzero first Betti number rather than cutting
// handles.
Graph volumeContourTree(const OrganVolume &volume, ScalarField field);
} // namespace topology
