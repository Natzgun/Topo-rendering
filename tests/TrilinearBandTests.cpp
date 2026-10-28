#include "topology/medical/TrilinearBand.hpp"
#include "topology/medical/TrilinearLevelSet.hpp"
#include <iostream>
#include <stdexcept>
using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition) throw std::runtime_error(message);
}
}
int main() {
  try {
    const TrilinearCriticalValue left{-2000, 1, 2}, right{-2000, 1, 3};
    const auto between = trilinearBetweenValues(left, right);
    require(compareTrilinearCriticalValues(left, {between, 0, 0}) < 0 &&
                compareTrilinearCriticalValues({between, 0, 0}, right) < 0,
            "Exact separator failed outside the unit scalar interval");
    const TrilinearCell plane({0, 1, 0, 1, 0, 1, 0, 1});
    require(trilinearBandConnectivity(plane, 0, 1).count == 1, "Full band disconnected");
    require(trilinearBandConnectivity(plane, 2, 3).count == 0, "Empty band has components");
    const TrilinearCell product({.25, -.25, -.25, .25, .25, -.25, -.25, .25});
    for (int axis = 0; axis < 3; ++axis) {
      const auto two = trilinearBandConnectivity(product, TrilinearRational(1, 16),
          TrilinearRational(1, 8), axis, glm::dvec3(.875, .75, .5));
      require(two.count == 2 && two.pointEdge >= 0, "Band sheets or point owner lost");
      require(trilinearBandConnectivity(product, TrilinearRational(-1, 16),
          TrilinearRational(1, 16), axis).count == 1, "Saddle band must connect");
    }
    for (unsigned code = 0; code < 6561; ++code) {
      unsigned digits = code;
      std::array<double, 8> values;
      for (auto &v : values) { v = int(digits % 3) - 1; digits /= 3; }
      const TrilinearCell cell(values);
      const auto level = trilinearLevelConnectivity(cell, 0);
      const auto band = trilinearBandConnectivity(cell, TrilinearRational(-1, 3),
                                                   TrilinearRational(2, 5));
      for (int axis = 0; axis < 3; ++axis) {
        const auto zero = trilinearBandConnectivity(cell, 0, 0, axis);
        require(zero.component == level.component && zero.count == level.count,
                "Zero-width band disagrees with exact level oracle");
        const auto other = trilinearBandConnectivity(cell, TrilinearRational(-1, 3),
            TrilinearRational(2, 5), axis);
        require(other.component == band.component && other.count == band.count,
                "Band components depend on projection axis");
      }
    }
    std::cout << "PASS exact rational bands, point ownership and 6561-cell differential corpus\n";
  } catch (const std::exception &error) { std::cerr << "FAIL: " << error.what() << '\n'; return 1; }
}
