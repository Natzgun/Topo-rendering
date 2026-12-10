#pragma once
// Floating-point filter for exact trilinear predicates. An Interval encloses a
// real number; a sign read from it is certain, and when it is not, the caller
// evaluates the predicate with rationals. It never approximates a result.
// Requires IEEE binary64 with round-to-nearest and no excess precision.
#include "TrilinearExact.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

namespace topology::detail {
struct Interval {
  double low = 0, high = 0;
  bool exactZero() const { return low == 0 && high == 0; }
  std::optional<int> sign() const {
    if (low > 0) return 1;
    if (high < 0) return -1;
    if (exactZero()) return 0;
    return std::nullopt;
  }
};
// A rounded result moved one representable number outwards; NaN carries no bound.
inline double roundDown(double x) {
  constexpr double infinity = std::numeric_limits<double>::infinity();
  return std::isnan(x) ? -infinity : std::nextafter(x, -infinity);
}
inline double roundUp(double x) {
  constexpr double infinity = std::numeric_limits<double>::infinity();
  return std::isnan(x) ? infinity : std::nextafter(x, infinity);
}
inline Interval everything() {
  constexpr double infinity = std::numeric_limits<double>::infinity();
  return {-infinity, infinity};
}
inline Interval operator+(const Interval &a, const Interval &b) {
  if (a.exactZero()) return b;
  if (b.exactZero()) return a;
  return {roundDown(a.low + b.low), roundUp(a.high + b.high)};
}
inline Interval operator-(const Interval &a) { return {-a.high, -a.low}; }
inline Interval operator-(const Interval &a, const Interval &b) { return a + -b; }
inline Interval operator*(const Interval &a, const Interval &b) {
  if (a.exactZero() || b.exactZero()) return {};
  const double p[4]{a.low*b.low, a.low*b.high, a.high*b.low, a.high*b.high};
  for (double v : p)
    if (std::isnan(v)) return everything();
  return {roundDown(std::min({p[0], p[1], p[2], p[3]})), roundUp(std::max({p[0], p[1], p[2], p[3]}))};
}
// Of a number known to be nonnegative.
inline Interval squareRoot(const Interval &a) {
  if (a.exactZero()) return {};
  return {std::max(0., roundDown(std::sqrt(std::max(0., a.low)))), roundUp(std::sqrt(std::max(0., a.high)))};
}
inline Interval enclose(const Rational &r) {
  const Integer &numerator = boost::multiprecision::numerator(r);
  const Integer &denominator = boost::multiprecision::denominator(r);
  if (numerator == 0) return {};
  const bool negative = numerator < 0;
  const Integer magnitude = negative ? Integer(-numerator) : numerator;
  const int top = int(boost::multiprecision::msb(magnitude));
  const int bottom = int(boost::multiprecision::msb(denominator));
  Interval result;
  if (top < 53 && bottom < 53) {
    const double n = double(magnitude.convert_to<std::uint64_t>());
    const double d = double(denominator.convert_to<std::uint64_t>());
    if (denominator == 1) result = {n, n};
    else result = {roundDown(n / d), roundUp(n / d)};
  } else {
    // |r| lies in [q, q+1) * 2^shift for the integer quotient q of about 62 bits.
    const int shift = top - bottom - 62;
    const Integer quotient = shift >= 0 ? Integer((magnitude >> shift) / denominator)
                                        : Integer((magnitude << -shift) / denominator);
    const auto q = quotient.convert_to<std::uint64_t>();
    result = {roundDown(std::ldexp(roundDown(double(q)), shift)), roundUp(std::ldexp(roundUp(double(q + 1)), shift))};
  }
  return negative ? -result : result;
}
} // namespace topology::detail
