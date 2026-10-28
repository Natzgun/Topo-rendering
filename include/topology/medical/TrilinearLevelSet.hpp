#pragma once
#include "topology/medical/TrilinearField.hpp"

namespace topology {
struct TrilinearLevelConnectivity {
  // Edge a*4+u+2*v runs along axis a, with fixed coordinates on
  // b=(a+1)%3 and c=(a+2)%3. Labels are the smallest edge in each component
  // of the CLOSED level set f=level, or -1 when that edge misses the level.
  // A constant edge is one connected anchor, not an arbitrary perturbed point.
  std::array<int, 12> component;
  unsigned count = 0;
};
// Exact binary64-input reference, including critical levels and plateaus.
// Every local level component meets a cube edge. No triangulation is used.
TrilinearLevelConnectivity trilinearLevelConnectivity(const TrilinearCell &cell,
    double level, int projectionAxis = 2);
} // namespace topology
