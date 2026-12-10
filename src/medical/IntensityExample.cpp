#include "topology/medical/IntensityExample.hpp"
#include "topology/medical/VolumeTopology.hpp"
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

Graph intensityExampleTree(const OrganVolume &volume) {
  if (volume.scalar.size() != volume.mask.size())
    throw std::invalid_argument("Synthetic scalar field and mask are not aligned");
  // Extend the synthetic field with its 90 HU cap only for topology; the
  // exterior cannot create a connection below the last teaching threshold.
  OrganVolume grid;
  grid.dimensions = volume.dimensions;
  grid.scalar = volume.scalar;
  grid.mask.assign(volume.mask.size(), 1);
  grid.count = grid.mask.size();
  for (unsigned i = 0; i < grid.count; ++i)
    if (!volume.mask[i]) grid.scalar[i] = volume.maximum;
  auto tree = volumeMergeTree(grid);
  for (auto &node : tree.nodes)
    node.members.erase(std::remove_if(node.members.begin(), node.members.end(),
        [&](unsigned i) { return !volume.mask[i]; }), node.members.end());
  return tree;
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

std::vector<float> intensityProfile(const OrganVolume &v, int y, int z) {
  if (y < 0 || y >= v.dimensions.y || z < 0 || z >= v.dimensions.z)
    throw std::out_of_range("Profile line lies outside the volume");
  std::vector<float> profile;
  for (int x = 0; x < v.dimensions.x; ++x) {
    const auto i = v.index({x, y, z});
    profile.push_back(v.mask[i] ? v.scalar[i] : v.maximum);
  }
  return profile;
}

float IntensityTerrain::height(float hu) const {
  // Same vertical extent as the teaching surfaces (about -1.6 .. 1.6).
  return -1.6f + 3.2f * (hu - minimumHu) / (maximumHu - minimumHu);
}

IntensityTerrain intensityTerrain(const OrganVolume &v, int slice) {
  if (slice < 0 || slice >= v.dimensions.z || v.scalar.size() != v.mask.size())
    throw std::invalid_argument("Terrain needs an aligned field and a valid slice");
  IntensityTerrain terrain;
  terrain.minimumHu = v.minimum;
  terrain.maximumHu = v.maximum;
  auto &mesh = terrain.mesh;
  mesh.minHeight = terrain.height(v.minimum);
  mesh.maxHeight = terrain.height(v.maximum);
  const int w = v.dimensions.x, h = v.dimensions.y;
  const float scale = 3.8f / float(std::max(w, h) - 1);
  std::vector<int> vertexOf(std::size_t(w) * h, -1);
  const auto hu = [&](int x, int y) {
    const auto i = v.index({std::clamp(x, 0, w - 1), std::clamp(y, 0, h - 1), slice});
    return v.mask[i] ? v.scalar[i] : v.maximum;
  };
  for (int y = 0; y < h; ++y)
    for (int x = 0; x < w; ++x) {
      const auto id = v.index({x, y, slice});
      if (!v.mask[id]) continue;
      vertexOf[std::size_t(y) * w + x] = int(mesh.vertices.size());
      terrain.voxels.push_back(id);
      // Image rows run away from the viewer; HU is the vertical axis.
      const glm::vec3 position((x - 0.5f * (w - 1)) * scale,
                               terrain.height(v.scalar[id]),
                               (y - 0.5f * (h - 1)) * scale);
      const float dx = terrain.height(hu(x + 1, y)) - terrain.height(hu(x - 1, y));
      const float dy = terrain.height(hu(x, y + 1)) - terrain.height(hu(x, y - 1));
      mesh.vertices.push_back({position, glm::normalize(glm::vec3(-dx, 2 * scale, -dy))});
    }
  for (int y = 0; y + 1 < h; ++y)
    for (int x = 0; x + 1 < w; ++x) {
      const int a = vertexOf[std::size_t(y) * w + x], b = vertexOf[std::size_t(y) * w + x + 1];
      const int c = vertexOf[std::size_t(y + 1) * w + x], d = vertexOf[std::size_t(y + 1) * w + x + 1];
      if (a < 0 || b < 0 || c < 0 || d < 0) continue;
      mesh.triangles.push_back({unsigned(a), unsigned(c), unsigned(b)});
      mesh.triangles.push_back({unsigned(b), unsigned(c), unsigned(d)});
    }
  return terrain;
}

const HuLessonStep &huLessonStep(float t) {
  static const HuLessonStep steps[] = {
      {-1e30f, 0, "Dry landscape",
       "No voxel has HU <= t yet. The water plane lies below the darkest voxel."},
      {20, 1, "Minimum A: a component is born",
       "The darkest voxel (A, 20 HU) is the bottom of a valley. Water starts "
       "a lake there: a leaf of the tree. On the torus this is the lowest point."},
      {25, 2, "Minimum B: a second, separate lake",
       "B (25 HU) is another valley. Both lakes are below t, but every path "
       "from A to B crosses brighter voxels, so they stay two components and "
       "the cut shows two isocontours."},
      {60, 1, "Saddle at 60 HU: the lakes merge",
       "Of all paths from A to B, the best one climbs no higher than 60 HU "
       "(the pass at the centre). Once t reaches it the lakes touch: two "
       "branches join in one node, like the two arms of the torus."},
      {90, 1, "Maximum: the whole domain",
       "The 90 HU rim is the highest ground. At t = 90 every voxel is under "
       "water and the sweep ends at the root."},
  };
  const HuLessonStep *current = &steps[0];
  for (const auto &step : steps)
    if (t >= step.from) current = &step;
  return *current;
}
} // namespace topology
