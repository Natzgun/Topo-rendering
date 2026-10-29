#pragma once
#include "topology/medical/TrilinearStationaryValues.hpp"

namespace topology::detail {
// Exact integer filter (bounded inputs) or arbitrary-precision fallback.
// Constant cells need no extra widget: their connected edge plateau is complete.
bool trilinearCellNeedsInterior(const std::array<float, 8> &values);
std::optional<TrilinearCriticalValue> trilinearCellFaceValue(
    const std::array<float, 8> &values, int face);
struct TrilinearCellKernel {
  std::vector<TrilinearCriticalValue> values;
  std::vector<std::array<unsigned, 2>> edges;
  std::array<unsigned, 8> corners;
  std::array<int, 6> faces;
};
// Native edges and exact face widgets suffice when there is no interior
// stationary set. Otherwise derive the widget from the exact local quotient.
TrilinearCellKernel trilinearCellKernel(const std::array<float, 8> &values);
// Independent global-band construction retained for differential acceptance.
TrilinearCellKernel trilinearCellKernelReference(const std::array<float, 8> &values);
} // namespace topology::detail
