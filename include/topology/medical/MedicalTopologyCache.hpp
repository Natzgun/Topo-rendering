#pragma once
#include "topology/medical/ContourBranches.hpp"
#include <filesystem>
#include <memory>

namespace topology {
// Matches the five discrete/PL medical viewer modes. Trilinear uses its own
// exact-value cache; do not substitute one interpolant for another.
enum class MedicalTopologyMode { Mapper, Merge, Split, BandPreview, ContourPL };

struct CachedMedicalTopology {
  Graph graph;
  std::shared_ptr<ContourSegmentation> segmentation;
  std::shared_ptr<ContourBranches> branches;
  bool hit = false;
  std::string status;
};

// Persistent, content-addressed topology only. Does not retain labels, CT
// textures, drawing filters, selections or TF edits. An empty directory disables
// persistence. Invalid/unwritable cache entries never prevent fresh computation.
CachedMedicalTopology cachedMedicalTopology(const OrganVolume &volume,
    ScalarField field, MedicalTopologyMode mode, int intervals, float overlap,
    const std::filesystem::path &directory = {}, bool rebuild = false);
} // namespace topology
