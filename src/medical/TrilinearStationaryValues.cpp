#include "topology/medical/TrilinearStationaryValues.hpp"
#include "TrilinearExact.hpp"
#include <algorithm>

namespace topology {
namespace {
using namespace detail;
bool interior(const ExactRoot &x) {
  return compare(x, {0, 0, 0}) > 0 && compare(x, {1, 0, 0}) < 0;
}
// k=0: the gradient is an affine system with symmetric zero-diagonal Hessian.
// Its rank is 0, 2 or 3. A rank-two stationary line has one constant value.
std::vector<TrilinearStationaryValue> quadraticStationary(
    const std::array<Rational, 8> &v) {
  std::array<std::array<Rational, 4>, 3> m{{
      {0, v[3], v[5], -v[1]}, {v[3], 0, v[6], -v[2]},
      {v[5], v[6], 0, -v[4]}}};
  std::array<int, 3> pivot{-1, -1, -1};
  int rank = 0;
  for (int col = 0; col < 3; ++col) {
    int row = rank;
    while (row < 3 && m[row][col] == 0)
      ++row;
    if (row == 3)
      continue;
    std::swap(m[row], m[rank]);
    const Rational divisor = m[rank][col];
    for (auto &entry : m[rank])
      entry /= divisor;
    for (int other = 0; other < 3; ++other)
      if (other != rank) {
        const Rational factor = m[other][col];
        for (int j = 0; j < 4; ++j)
          m[other][j] -= factor*m[rank][j];
      }
    pivot[rank++] = col;
  }
  for (int row = rank; row < 3; ++row)
    if (m[row][3] != 0)
      return {};
  if (rank == 0)
    return {{{v[0], 0, 0}, true}};
  std::array<Rational, 3> point{};
  Rational low = 0, high = 1;
  int free = -1;
  for (int col = 0; col < 3; ++col)
    if (std::find(pivot.begin(), pivot.end(), col) == pivot.end())
      free = col;
  for (int row = 0; row < rank; ++row) {
    const Rational p = m[row][3];
    const Rational q = free < 0 ? Rational(0) : Rational(-m[row][free]);
    if (q == 0) {
      if (p <= 0 || p >= 1)
        return {};
    } else {
      Rational a = -p/q, b = (1 - p)/q;
      if (a > b)
        std::swap(a, b);
      low = std::max(low, a);
      high = std::min(high, b);
    }
  }
  if (low >= high)
    return {};
  const Rational t = (low + high)/2;
  if (free >= 0)
    point[free] = t;
  for (int row = 0; row < rank; ++row)
    point[pivot[row]] = m[row][3] - (free < 0 ? Rational(0) : Rational(m[row][free]*t));
  const auto &x = point[0], &y = point[1], &z = point[2];
  const Rational value = v[0] + v[1]*x + v[2]*y + v[4]*z +
                         v[3]*x*y + v[5]*x*z + v[6]*y*z;
  return {{{value, 0, 0}, rank < 3}};
}
} // namespace
int compareTrilinearCriticalValues(const TrilinearCriticalValue &a,
                                   const TrilinearCriticalValue &b) {
  if (a.d < 0 || b.d < 0)
    throw std::invalid_argument("Critical-value radicands must be nonnegative");
  return detail::compare(a, b);
}
std::vector<TrilinearStationaryValue> trilinearBodyStationaryValues(
    const TrilinearCell &cell) {
  using namespace detail;
  std::array<Rational, 8> v;
  for (int i = 0; i < 8; ++i)
    v[i] = binary(cell.value({i & 1, (i >> 1) & 1, (i >> 2) & 1}));
  // Boolean-lattice differences give coefficients of x^i*y^j*z^k exactly.
  for (int axis = 0; axis < 3; ++axis)
    for (int i = 0; i < 8; ++i)
      if (i & (1 << axis))
        v[i] -= v[i ^ (1 << axis)];
  const Rational k = v[7];
  if (k == 0)
    return quadraticStationary(v);
  // Shift to F=A+B*X+C*Y+D*Z+k*X*Y*Z, X=x+h/k, etc.
  const std::array<Rational, 3> shift{v[6]/k, v[5]/k, v[3]/k};
  const std::array<Rational, 3> linear{
      v[1] - v[3]*v[5]/k, v[2] - v[3]*v[6]/k, v[4] - v[5]*v[6]/k};
  const Rational a = v[0] - v[1]*shift[0] - v[2]*shift[1] - v[4]*shift[2] +
                      2*v[3]*v[5]*v[6]/(k*k);
  int nonzero = 0, axis = -1, interiorShifts = 0;
  for (int i = 0; i < 3; ++i) {
    if (linear[i] != 0) {
      ++nonzero;
      axis = i;
    }
    interiorShifts += interior({-shift[i], 0, 0});
  }
  if (nonzero == 0) {
    if (interiorShifts >= 2)
      return {{{a, 0, 0}, true}};
    return {};
  }
  if (nonzero == 2)
    return {}; // Two nonzero product constraints contradict the third, zero one.
  if (nonzero == 1) {
    if (!interior({-shift[axis], 0, 0}))
      return {};
    const auto &u = shift[(axis + 1) % 3], &w = shift[(axis + 2) % 3];
    const std::array<Rational, 4> products{u*w, (u + 1)*w, u*(w + 1), (u + 1)*(w + 1)};
    const auto bounds = std::minmax_element(products.begin(), products.end());
    const Rational target = -linear[axis]/k;
    if (target > *bounds.first && target < *bounds.second)
      return {{{a, 0, 0}, true}};
    return {};
  }
  const Rational d = -linear[1]*linear[2]/(k*linear[0]);
  if (d <= 0)
    return {};
  std::vector<TrilinearStationaryValue> result;
  for (int sign : {-1, 1}) {
    const ExactRoot x{-shift[0], sign, d};
    const ExactRoot y{-shift[1], -sign*linear[2]/(k*d), d};
    const ExactRoot z{-shift[2], -sign*linear[1]/(k*d), d};
    if (interior(x) && interior(y) && interior(z))
      result.push_back({{a, 2*linear[0]*sign, d}, false});
  }
  std::sort(result.begin(), result.end(), [](const auto &x, const auto &y) {
    return compare(x.value, y.value) < 0;
  });
  return result;
}
} // namespace topology
