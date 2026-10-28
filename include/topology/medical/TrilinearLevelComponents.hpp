#pragma once
#include "topology/medical/TrilinearLevelSet.hpp"
#include "topology/medical/TrilinearBand.hpp"
#include <limits>
#include <vector>

namespace topology {
// Grid-edge IDs: x edges first, then y, then z; each block is x-fastest.
// Coordinates denote the edge's low endpoint in the native sample-center grid.
std::size_t trilinearGridEdgeCount(glm::ivec3 dimensions);
std::size_t trilinearGridEdgeIndex(glm::ivec3 dimensions, int axis, glm::ivec3 low);

struct TrilinearGridComponents {
  static constexpr std::size_t absent = std::numeric_limits<std::size_t>::max();
  glm::ivec3 dimensions{0};
  // Canonical smallest intersected grid-edge ID in each global f=level component.
  std::vector<std::size_t> component;
  std::size_t count = 0, visitedCells = 0, exactCells = 0;
};
struct TrilinearLevelComponents : TrilinearGridComponents {
  double level = 0;
};
TrilinearGridComponents trilinearBandComponents(const TrilinearField &field,
    const TrilinearRational &low, const TrilinearRational &high,
    std::size_t maxEdgeTableBytes = 256u*1024u*1024u);
// Dense CPU correctness reference over the COMPLETE rectangular field.
// maxEdgeTableBytes bounds the dense output/union table, not temporary exact
// arithmetic. Exceeding the budget fails explicitly; no sampling/cropping fallback.
TrilinearLevelComponents trilinearLevelComponents(const TrilinearField &field,
    double level, std::size_t maxEdgeTableBytes = 256u*1024u*1024u);
} // namespace topology
