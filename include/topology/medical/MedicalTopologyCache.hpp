#pragma once
#include "topology/medical/Volume.hpp"
#include "topology/topology/Graph.hpp"
#include <filesystem>

namespace topology {
// Matches the four discrete medical viewer modes. Trilinear uses its own
// exact-value cache; do not substitute one interpolant for another.
enum class MedicalTopologyMode { Mapper, Merge, Split, Reeb, ContourTree };

struct CachedMedicalTopology {
  Graph graph;
  bool hit = false;
  std::string status;
};

// Persistent, content-addressed topology only. Does not retain labels, CT
// textures, drawing filters, selections or TF edits. An empty directory disables
// persistence. Invalid/unwritable cache entries never prevent fresh computation.
CachedMedicalTopology cachedMedicalTopology(const OrganVolume &volume,
    ScalarField field, MedicalTopologyMode mode, int intervals, float overlap,
    const std::filesystem::path &directory = {}, bool rebuild = false, double threshold = 0);
} // namespace topology
