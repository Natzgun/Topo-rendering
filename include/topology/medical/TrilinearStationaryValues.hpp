#pragma once
#include "topology/medical/TrilinearField.hpp"
#include <boost/multiprecision/cpp_int.hpp>
#include <vector>

namespace topology {
// Exact a+b*sqrt(d), with rational coefficients and d>=0. Never round these
// values to binary64 to order events or choose an event's topology.
struct TrilinearCriticalValue {
  boost::multiprecision::cpp_rational a = 0, b = 0, d = 0;
};
int compareTrilinearCriticalValues(const TrilinearCriticalValue &a,
                                   const TrilinearCriticalValue &b);
struct TrilinearStationaryValue {
  TrilinearCriticalValue value;
  bool continuum = false;
};
// All distinct stationary VALUES attained in the OPEN cell interior, sorted
// exactly. Non-isolated stationary sets are represented by their value, not
// fabricated isolated points. This does not classify index or region incidence.
std::vector<TrilinearStationaryValue> trilinearBodyStationaryValues(
    const TrilinearCell &cell);
} // namespace topology
