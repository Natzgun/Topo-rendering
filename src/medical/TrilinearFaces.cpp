#include "topology/medical/TrilinearCriticalPoints.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace topology {
namespace {
void requireFace(int axis, int side) {
  if (axis < 0 || axis > 2 || side < 0 || side > 1)
    throw std::invalid_argument("Expected face axis 0..2 and side 0..1");
}
} // namespace
TrilinearFaceKey trilinearFaceKey(glm::ivec3 cell, int axis, int side) {
  requireFace(axis, side);
  cell[axis] += side;
  return {cell, axis};
}
FaceSaddleResult trilinearFaceSaddle(const TrilinearCell &cell, int axis,
                                   int side) {
  requireFace(axis, side);
  const int u = (axis + 1) % 3, v = (axis + 2) % 3;
  glm::dvec3 p(0);
  p[axis] = side;
  const long double a = cell.value(p);
  p[u] = 1;
  const long double b = cell.value(p) - a;
  p[u] = 0;
  p[v] = 1;
  const long double c = cell.value(p) - a;
  p[u] = 1;
  const long double d = (cell.value(p) - a) - b - c;
  // f(u,v) = a + b*u + c*v + d*u*v. An affine/constant face needs no
  // interior saddle: its grid edges already capture sub/superlevel connectivity.
  if (d == 0)
    return {};
  const long double x = -c / d, y = -b / d;
  if (x <= 0 || x >= 1 || y <= 0 || y >= 1)
    return {};
  // No perturbation or snapping near an edge: leave difficult predicates open.
  constexpr long double guard = 1e-12L;
  if (std::min({x, 1 - x, y, 1 - y}) < guard)
    return {CriticalPointStatus::Uncertain, std::nullopt};
  p[u] = static_cast<double>(x);
  p[v] = static_cast<double>(y);
  return {CriticalPointStatus::Resolved, TrilinearSaddle{p, cell.value(p), 1}};
}
} // namespace topology
