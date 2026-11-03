#pragma once
#include "topology/medical/TrilinearContourTree.hpp"
#include <filesystem>
#include <string>

namespace topology {
struct TrilinearCachedTree {
  TrilinearContourTree tree;
  bool hit = false;
  std::string status;
};
// Cache only the expensive exact production tree. Derived branch metrics and
// display edits are not persisted. The returned tree borrows source as usual.
// Invalid/missing/unwritable entries fall back to construction; cancellation
// still propagates. An empty directory disables persistence.
TrilinearCachedTree cachedTrilinearProductionTree(const MedicalVolume &source,
    const std::filesystem::path &directory, const TrilinearBuildOptions &options = {},
    bool rebuild = false);
} // namespace topology
