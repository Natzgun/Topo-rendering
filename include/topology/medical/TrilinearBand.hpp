#pragma once
#include "topology/medical/TrilinearStationaryValues.hpp"

namespace topology {
using TrilinearRational = boost::multiprecision::cpp_rational;
TrilinearRational trilinearBetweenValues(const TrilinearCriticalValue &left,
                                        const TrilinearCriticalValue &right);
struct TrilinearBandConnectivity {
  std::array<int, 12> component;
  unsigned count = 0;
  // Canonical edge of the component containing queryPoint, or -1 outside band.
  int pointEdge = -1;
};
// Exact CLOSED preimage low<=f<=high. Rational bounds avoid rounding separators
// between irrational events. Edge numbering matches TrilinearLevelConnectivity.
TrilinearBandConnectivity trilinearBandConnectivity(const TrilinearCell &cell,
    const TrilinearRational &low, const TrilinearRational &high,
    int projectionAxis = 2, std::optional<glm::dvec3> queryPoint = std::nullopt);
// The same decomposition with every predicate evaluated in rationals, without the
// floating-point filter. Reference for tests.
TrilinearBandConnectivity trilinearBandConnectivityExact(const TrilinearCell &cell,
    const TrilinearRational &low, const TrilinearRational &high,
    int projectionAxis = 2, std::optional<glm::dvec3> queryPoint = std::nullopt);
} // namespace topology
