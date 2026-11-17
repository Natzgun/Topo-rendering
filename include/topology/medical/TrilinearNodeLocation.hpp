#pragma once
#include "topology/medical/TrilinearContourTree.hpp"
#include <string>

namespace topology {
enum class TrilinearLocationKind { Unresolved, NativeVertex, FaceSaddle, BodySaddle };
struct TrilinearNodeLocation {
  TrilinearLocationKind kind = TrilinearLocationKind::Unresolved;
  glm::dvec3 indexPosition{0};
  std::string reason;
};
// Resolve production graph provenance, never reinterpret extra anchor IDs as
// voxel indices. Coordinates approximate an exactly associated event; they do
// not certify isolation of a contracted global plateau or a cancellation.
// Native requests are O(requests). Extra events replay the bounded cell graph
// once for the whole batch (also works for unchanged cached production trees).
std::vector<TrilinearNodeLocation> trilinearNodeLocations(
    const TrilinearContourTree &tree, const std::vector<unsigned> &nodes,
    const TrilinearBuildOptions &options = {});
} // namespace topology
