#pragma once
#include "topology/medical/Volume.hpp"
#include "topology/topology/Graph.hpp"

namespace topology {
// Memberships are crop indices; sourceIds maps them back to the original CT.
// Mapper uses native samples and face (6-neighbor) connectivity.
Graph volumeMapper(const OrganVolume &volume, int intervals, float overlap);
// TTK on a filled rectangular sample grid. Superarcs are subdivided with
// selectable region nodes; their members are crop indices.
Graph volumeReebGraph(const OrganVolume &volume);
// TTK join (sublevels) or split (superlevels) on the same PL grid.
Graph volumeContourTreePL(const OrganVolume &volume);
Graph volumeMergeTree(const OrganVolume &volume, bool descending = false, double threshold = 0);
} // namespace topology
