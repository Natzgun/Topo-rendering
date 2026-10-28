#pragma once
#include "topology/medical/TrilinearField.hpp"
#include <vector>

namespace topology {
enum class CriticalPointStatus { Resolved, Degenerate, Uncertain };
struct TrilinearSaddle {
  glm::dvec3 position{}; // Local cell coordinates.
  double value = 0;
  unsigned index = 1; // Number of negative Hessian eigenvalues on its stratum.
};
struct FaceSaddleResult {
  CriticalPointStatus status = CriticalPointStatus::Resolved;
  std::optional<TrilinearSaddle> saddle;
};
// A face is identified by its normal axis and its lower global grid vertex.
// Cell (x,y,z)'s upper face equals its neighbor's lower face, without rounding.
struct TrilinearFaceKey {
  glm::ivec3 lower{};
  int axis = 0;
  bool operator==(const TrilinearFaceKey &other) const {
    return axis == other.axis && lower == other.lower;
  }
};
TrilinearFaceKey trilinearFaceKey(glm::ivec3 cell, int axis, int side);
FaceSaddleResult trilinearFaceSaddle(const TrilinearCell &cell, int axis,
                                   int side);
struct BodySaddleResult {
  CriticalPointStatus status = CriticalPointStatus::Resolved;
  std::vector<TrilinearSaddle> saddles;
};
// Analytic elimination of grad(f)=0. A non-resolved result is not an empty cell.
BodySaddleResult trilinearBodySaddles(const TrilinearCell &cell);
} // namespace topology
