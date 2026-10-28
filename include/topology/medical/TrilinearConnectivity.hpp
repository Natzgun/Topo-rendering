#pragma once
#include "topology/medical/TrilinearField.hpp"

namespace topology {
struct TrilinearConnectivity {
  // Exact components of the CLOSED sublevel f<=level (or superlevel f>=level).
  // Each active corner is labeled by its component's smallest corner index;
  // inactive corners have -1. Every component contains a corner.
  std::array<int, 8> component;
  unsigned count = 0;
};
// Exact for the binary64 corner values and finite level, including critical
// levels, constant cells and stationary continua. No perturbation or epsilon.
// projectionAxis changes the computation, not the answer; useful for validation.
TrilinearConnectivity trilinearConnectivity(const TrilinearCell &cell,
    double level, bool upper = false, int projectionAxis = 2);
struct TrilinearFaceConnectivity {
  std::array<int, 4> component; // u+2*v, u=(axis+1)%3, v=(axis+2)%3.
  unsigned count = 0;
};
TrilinearFaceConnectivity trilinearFaceConnectivity(const TrilinearCell &cell,
    int axis, int side, double level, bool upper = false);
} // namespace topology
