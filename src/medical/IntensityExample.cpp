#include "topology/medical/IntensityExample.hpp"
#include <glm/gtc/matrix_transform.hpp>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace topology {
OrganVolume makeIntensityExample() {
  OrganVolume v;
  v.dimensions = {49, 33, 25};
  v.voxelToPatient = glm::translate(glm::mat4(1), glm::vec3(-24, -16, -12));
  const unsigned size = v.dimensions.x * v.dimensions.y * v.dimensions.z;
  v.density.resize(size);
  v.mask.resize(size);
  v.sourceIds.resize(size);
  std::iota(v.sourceIds.begin(), v.sourceIds.end(), 0);
  for (unsigned i = 0; i < size; ++i) {
    const auto p = glm::vec3(v.coordinates(i)) - glm::vec3(24, 16, 12);
    const auto normalized = p / glm::vec3(23, 15, 11);
    v.mask[i] = glm::dot(normalized, normalized) <= 1;
    v.count += v.mask[i];
    const auto a = p - glm::vec3(-10, 0, 0), b = p - glm::vec3(10, 0, 0);
    v.density[i] = v.mask[i] ? std::min({90.f, 20.f + 0.4f * glm::dot(a, a),
                                         25.f + 0.35f * glm::dot(b, b)})
                             : -1000.f;
  }
  v.setField(ScalarField::Hounsfield);
  return v;
}

SublevelState sublevelState(const OrganVolume &v, float threshold) {
  if (!std::isfinite(threshold) || v.scalar.size() != v.mask.size())
    throw std::invalid_argument("Sublevel count requires a finite threshold "
                                "and aligned scalar/mask arrays");
  SublevelState state;
  std::vector<uint8_t> remaining(v.mask.size());
  for (unsigned i = 0; i < remaining.size(); ++i) {
    remaining[i] = v.mask[i] && v.scalar[i] <= threshold;
    state.voxels += remaining[i];
  }
  for (unsigned seed = 0; seed < remaining.size(); ++seed)
    if (remaining[seed]) {
      ++state.components;
      std::vector<unsigned> pending{seed};
      remaining[seed] = 0;
      for (size_t k = 0; k < pending.size(); ++k)
        v.neighbors(pending[k], [&](unsigned n) {
          if (remaining[n]) {
            remaining[n] = 0;
            pending.push_back(n);
          }
        });
    }
  return state;
}
} // namespace topology
