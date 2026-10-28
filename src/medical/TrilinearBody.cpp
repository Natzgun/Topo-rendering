#include "topology/medical/TrilinearCriticalPoints.hpp"
#include <algorithm>
#include <cmath>

namespace topology {
BodySaddleResult trilinearBodySaddles(const TrilinearCell &cell) {
  using Real = long double;
  constexpr Real guard = 1e-12L;
  const auto unresolved = [](CriticalPointStatus status) {
    return BodySaddleResult{status, {}};
  };
  std::array<Real, 8> values;
  for (int i = 0; i < 8; ++i)
    values[i] = cell.value({i & 1, (i >> 1) & 1, (i >> 2) & 1});
  const auto bounds = std::minmax_element(values.begin(), values.end());
  const Real low = *bounds.first, span = *bounds.second - low;
  if (span == 0)
    return {}; // A constant cell needs no isolated event.
  for (auto &v : values)
    v = (v - low) / span;
  // A partial derivative is bilinear. A nonzero weak sign on its four
  // corners proves a strict sign in the open cell (positive basis weights).
  for (int a = 0; a < 3; ++a) {
    bool nonnegative = true, nonpositive = true, nonzero = false;
    for (int i = 0; i < 8; ++i)
      if (!(i & (1 << a))) {
        const Real d = values[i | (1 << a)] - values[i];
        nonnegative &= d >= 0;
        nonpositive &= d <= 0;
        nonzero |= d != 0;
      }
    if (nonzero && (nonnegative || nonpositive))
      return {};
  }
  // Choose the elimination chart with the largest mixed derivative endpoints.
  std::array<int, 3> axes{0, 1, 2};
  std::array<Real, 8> coefficients{};
  Real best = -1;
  for (auto chart : {std::array<int, 3>{0, 1, 2}, {0, 2, 1}, {1, 2, 0}}) {
    std::array<Real, 8> c;
    for (int i = 0; i < 8; ++i) {
      int original = 0;
      for (int a = 0; a < 3; ++a)
        original |= ((i >> a) & 1) << chart[a];
      c[i] = values[original];
    }
    for (int a = 0; a < 3; ++a)
      for (int i = 0; i < 8; ++i)
        if (i & (1 << a))
          c[i] -= c[i ^ (1 << a)];
    const Real score = std::max(std::abs(c[3]), std::abs(c[3] + c[7]));
    if (score > best) {
      best = score;
      axes = chart;
      coefficients = c;
    }
  }
  // f=a+b*x+c*y+d*z+e*x*y+f*x*z+g*y*z+h*x*y*z.
  const Real b = coefficients[1], c = coefficients[2], d = coefficients[4],
             e = coefficients[3], f = coefficients[5], g = coefficients[6],
             h = coefficients[7];
  // U=e+h*z; x=-(c+g*z)/U, y=-(b+f*z)/U.
  // Substitution into f_z=0 yields A*z^2+B*z+C=0.
  Real A = h*(d*h - f*g), B = 2*e*(d*h - f*g),
       C = d*e*e - e*(f*c + g*b) + h*b*c;
  const Real scale = std::max({std::abs(A), std::abs(B), std::abs(C)});
  if (scale == 0)
    return unresolved(CriticalPointStatus::Degenerate);
  A /= scale;
  B /= scale;
  C /= scale;
  std::vector<Real> roots;
  if (A == 0) {
    if (B == 0)
      return {};
    roots.push_back(-C / B);
  } else {
    const Real discriminant = B*B - 4*A*C;
    const Real errorScale = B*B + std::abs(4*A*C);
    if (std::abs(discriminant) <= guard*errorScale)
      return unresolved(discriminant == 0 ? CriticalPointStatus::Degenerate
                                         : CriticalPointStatus::Uncertain);
    if (discriminant < 0)
      return {};
    const Real q = -.5L*(B + std::copysign(std::sqrt(discriminant), B));
    roots = {q / A, C / q};
  }
  BodySaddleResult result;
  for (Real z : roots) {
    if (z < -guard || z > 1 + guard)
      continue;
    if (z <= guard || z >= 1 - guard)
      return unresolved(CriticalPointStatus::Uncertain);
    const Real U = e + h*z, nx = c + g*z, ny = b + f*z;
    if (std::abs(U) < guard) {
      // Resultants may include an extraneous root where division is invalid.
      if (std::max(std::abs(nx), std::abs(ny)) > std::abs(U) + guard)
        continue;
      return unresolved(CriticalPointStatus::Degenerate);
    }
    const Real x = -nx / U, y = -ny / U;
    if (x < -guard || x > 1 + guard || y < -guard || y > 1 + guard)
      continue;
    if (std::min({x, 1 - x, y, 1 - y}) <= guard)
      return unresolved(CriticalPointStatus::Uncertain);
    const Real V = f + h*y, W = g + h*x;
    if (std::min({std::abs(U), std::abs(V), std::abs(W)}) < guard)
      return unresolved(CriticalPointStatus::Uncertain);
    if (std::abs(d + f*x + g*y + h*x*y) > 64*guard)
      return unresolved(CriticalPointStatus::Uncertain);
    glm::dvec3 p;
    p[axes[0]] = static_cast<double>(x);
    p[axes[1]] = static_cast<double>(y);
    p[axes[2]] = static_cast<double>(z);
    // Hessian trace is zero and det=2*U*V*W: no nondegenerate extrema.
    result.saddles.push_back({p, cell.value(p), U*V*W > 0 ? 2u : 1u});
  }
  std::sort(result.saddles.begin(), result.saddles.end(),
            [](const auto &a, const auto &b) { return a.value < b.value; });
  return result;
}
} // namespace topology
