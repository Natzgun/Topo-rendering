#pragma once
#include "topology/medical/TrilinearStationaryValues.hpp"

namespace topology {
struct TrilinearEventOccurrence {
  enum class Kind { Vertex, FaceStationary, BodyStationary };
  TrilinearCriticalValue value;
  Kind kind = Kind::Vertex;
  // Native vertex, minimal corner of a canonical grid face, or cell lower corner.
  glm::ivec3 lower{0};
  int axis = -1; // Face normal only; faces are shared, not duplicated per cell.
  bool continuum = false;
};
struct TrilinearEventSchedule {
  std::vector<TrilinearEventOccurrence> occurrences;
  // Equal-height batches [offset[i],offset[i+1]). Distinct spatial critical
  // sets at one height remain distinct occurrences, NOT one merged tree node.
  std::vector<std::size_t> offsets;
};
// Complete conservative schedule of possible topology-change HEIGHTS, including
// all native vertex values (even regular ones), exact face/body stationary values
// and plateaus. Does not compute critical-set incidence or a contour tree.
// Count budget is explicit; it is not a byte bound on multiprecision storage.
TrilinearEventSchedule trilinearEventSchedule(const TrilinearField &field,
    std::size_t maxOccurrences = 1000000);
} // namespace topology
