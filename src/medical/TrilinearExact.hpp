#pragma once
#include <boost/multiprecision/cpp_int.hpp>
#include "topology/medical/TrilinearStationaryValues.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace topology::detail {
static_assert(std::numeric_limits<double>::radix == 2 &&
              std::numeric_limits<double>::digits == 53 &&
              std::numeric_limits<double>::max_exponent == 1024,
              "Exact trilinear conversion requires binary64 double");
using Rational = boost::multiprecision::cpp_rational;
using Integer = boost::multiprecision::cpp_int;
using Polynomial = std::array<Rational, 3>; // Constant, linear, quadratic.
inline int sign(const Rational &x) { return x > 0 ? 1 : x < 0 ? -1 : 0; }

// Explicit binary conversion: no decimal approximation or rounding tolerance.
inline Rational binary(double value) {
  if (!std::isfinite(value))
    throw std::invalid_argument("Exact trilinear input must be finite");
  if (value == 0)
    return 0;
  int exponent;
  const double fraction = std::frexp(std::abs(value), &exponent);
  Integer numerator = static_cast<std::uint64_t>(std::ldexp(fraction, 53));
  if (value < 0)
    numerator = -numerator;
  exponent -= 53;
  return exponent >= 0 ? Rational(numerator << exponent)
                       : Rational(numerator, Integer(1) << -exponent);
}

// Exact real a+b*sqrt(d), d>=0. Only signs/order are needed, never a floating
// approximation to a root. Different roots may have different radicands.
using ExactRoot = TrilinearCriticalValue;
inline int radicalSign(const Rational &a, const Rational &b, const Rational &d) {
  if (b == 0 || d == 0)
    return sign(a);
  if (a == 0)
    return sign(b);
  if (sign(a) == sign(b))
    return sign(a);
  const int magnitude = sign(Rational(a*a - b*b*d));
  return magnitude == 0 ? 0 : magnitude > 0 ? sign(a) : sign(b);
}
inline int compare(const ExactRoot &x, const ExactRoot &y) {
  const Rational a = x.a - y.a, b = x.b, c = -y.b;
  const int first = radicalSign(a, b, x.d);
  const int second = y.d == 0 ? 0 : sign(c);
  if (first == 0)
    return second;
  if (second == 0 || first == second)
    return first;
  // The summands have opposite signs: squaring is now order preserving for
  // their magnitudes. One radical remains after cancellation.
  const int magnitude = radicalSign(Rational(a*a + b*b*x.d - c*c*y.d),
                                     Rational(2*a*b), x.d);
  return magnitude == 0 ? 0 : magnitude > 0 ? first : second;
}
inline int polynomialSign(const Polynomial &p, const ExactRoot &x) {
  return radicalSign(Rational(p[0] + p[1]*x.a + p[2]*(x.a*x.a + x.b*x.b*x.d)),
                      Rational(p[1]*x.b + 2*p[2]*x.a*x.b), x.d);
}
inline std::vector<ExactRoot> roots(const Polynomial &p) {
  if (p[2] == 0) {
    if (p[1] == 0)
      return {}; // Includes the zero polynomial: no isolated section boundary.
    return {{Rational(-p[0] / p[1]), 0, 0}};
  }
  const Rational d = p[1]*p[1] - 4*p[2]*p[0];
  if (d < 0)
    return {};
  const Rational a = -p[1] / (2*p[2]);
  if (d == 0)
    return {{a, 0, 0}};
  const Rational b = 1 / (2*p[2]);
  return {{a, b, d}, {a, -b, d}};
}
inline Rational separator(const ExactRoot &left, const ExactRoot &right) {
  if (compare(left, right) >= 0)
    throw std::logic_error("Exact sections must be strictly ordered");
  Rational low = 0, high = 1;
  for (;;) {
    const Rational middle = (low + high) / 2;
    const ExactRoot candidate{middle, 0, 0};
    if (compare(candidate, left) <= 0)
      low = middle;
    else if (compare(candidate, right) >= 0)
      high = middle;
    else
      return middle;
  }
}
} // namespace topology::detail
