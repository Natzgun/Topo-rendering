#include "topology/graphics/VolumeLighting.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
} // namespace

int main() {
  try {
    OrganVolume volume;
    volume.dimensions = {17, 17, 17};
    volume.voxelToPatient[0][0] = volume.voxelToPatient[1][1] = .5f;
    volume.voxelToPatient[2][2] = 2;
    volume.mask.assign(17 * 17 * 17, 0);
    volume.scalar.assign(volume.mask.size(), -1000);
    const glm::ivec3 center(8);
    const auto id = volume.index(center);
    volume.mask[id] = 2; // ROI codes must still count as occupied coverage.
    volume.scalar[id] = 40;
    const auto originalScalar = volume.scalar;
    const auto originalMask = volume.mask;
    const auto field = volumeLightingField(volume);
    float coverage = 0;
    for (const auto &value : field) {
      require(std::isfinite(value.x) && value.y >= 0 && value.y <= 1,
              "Lighting field must have finite scalar and bounded coverage");
      coverage += value.y;
      if (value.y > 1e-6f)
        require(std::abs(value.x / value.y - 40) < .0001f,
                "Background scalars must not contaminate organ lighting");
    }
    require(std::abs(coverage - 1) < .00001f,
            "Interior impulse must preserve normalized filter mass");
    const auto x = field[volume.index(center + glm::ivec3(4, 0, 0))];
    const auto z = field[volume.index(center + glm::ivec3(0, 0, 1))];
    require(std::abs(x.y / field[id].y - std::exp(-2.f)) < .00001f &&
                std::abs(x.y - z.y) < .00001f,
            "Equal physical offsets must have equal Gaussian attenuation");
    require(volume.scalar == originalScalar && volume.mask == originalMask,
              "Lighting preprocessing must not mutate scalar samples or labels");
    volume.density = volume.scalar;
    volume.scalar.clear();
    require(volumeLightingField(volume) == field,
            "Native HU lighting fallback changed the scalar field or required an unnecessary duplicate");
    volume.scalar = originalScalar;
    volume.mask.assign(volume.mask.size(), 0);
    for (const auto &value : volumeLightingField(volume))
      require(value == glm::vec2(0), "Empty mask must produce an empty field");
    volume.dimensions = {1, 1, 1};
    volume.scalar = {40};
    volume.mask = {1};
    require(volumeLightingField(volume)[0] == glm::vec2(40, 1),
            "Singleton axes must not produce invalid filter weights");
    volume.mask.clear();
    bool rejected = false;
    try {
      volumeLightingField(volume);
    } catch (const std::invalid_argument &) {
      rejected = true;
    }
    require(rejected, "Mismatched lighting arrays must be rejected");
    std::cout << "PASS normalized physical lighting field and native-data invariance\n";
  } catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
