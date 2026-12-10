#include "topology/medical/IntensityExample.hpp"
#include "topology/medical/VolumeTopology.hpp"
#include "topology/topology/LevelSet.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool value, const char *message) {
  if (!value)
    throw std::runtime_error(message);
}
} // namespace
int main() {
  try {
    const auto volume = makeIntensityExample();
    const auto originalMask = volume.mask;
    const auto originalScalar = volume.scalar;
    require(volume.minimum == 20 && volume.maximum == 90,
            "Unexpected synthetic HU range");
    require(volume.scalar[volume.index({14, 16, 12})] == 20,
            "Missing A minimum");
    require(volume.scalar[volume.index({34, 16, 12})] == 25,
            "Missing B minimum");
    require(volume.scalar[volume.index({24, 16, 12})] == 60,
            "Missing central 60 HU bridge");
    const auto tree = intensityExampleTree(volume);
    require(tree.nodes.size() >= 7 && tree.componentCount() == 1 &&
                tree.cycleRank() == 0,
            "HU example must have two births, a merge and a terminal plateau");
    std::set<float> events;
    std::vector<bool> covered(volume.mask.size(), false);
    for (const auto &node : tree.nodes) {
      if (node.interval != GraphNode::superarcRegionInterval) events.insert(node.position.y);
      for (unsigned id : node.members) {
        require(volume.mask.at(id), "Tree selection escaped synthetic domain");
        covered[id] = true;
      }
    }
    require(events == std::set<float>{20, 25, 60, 90},
            "Computed tree events differ from known filtration");
    for (unsigned i = 0; i < covered.size(); ++i)
      if (volume.mask[i]) {
        require(covered[i], "Tree lost voxel provenance");
        require(volume.sourceIds[i] == i, "Synthetic source index changed");
      }
    unsigned previousCount = 0;
    for (auto test : {std::pair<float, unsigned>{19, 0},
                      {20, 1},
                      {24, 1},
                      {25, 2},
                      {40, 2},
                      {59.999f, 2},
                      {60, 1},
                      {90, 1}}) {
      const auto state = sublevelState(volume, test.first);
      require(state.components == test.second,
              "Incorrect sublevel component count");
      require(state.voxels >= previousCount, "Sublevel sets are not nested");
      previousCount = state.voxels;
      int treeComponents = 0;
      for (const auto &node : tree.nodes)
        treeComponents += node.position.y <= test.first;
      for (const auto &edge : tree.edges)
        if (tree.nodes[edge.from].position.y <= test.first &&
            tree.nodes[edge.to].position.y <= test.first)
          --treeComponents;
      require(treeComponents == static_cast<int>(state.components),
              "Tree disagrees with voxel filtration");
    }
    require(previousCount == volume.count,
            "Final threshold did not reveal the complete domain");
    require(volume.mask == originalMask && volume.scalar == originalScalar,
            "Sweep modified source data");
    // 1D bridge: along the line through A and B the HU profile is two
    // valleys (20, 25) separated by a 60 HU pass at the centre.
    const auto profile = intensityProfile(volume, 16, 12);
    require(profile.size() == unsigned(volume.dimensions.x),
            "Profile must cover the whole A-B line");
    require(profile[14] == 20 && profile[34] == 25,
            "Profile must reach the A and B minima");
    require(*std::max_element(profile.begin() + 14, profile.begin() + 35) == 60 &&
                profile[24] == 60,
            "Highest point between the valleys must be the 60 HU pass");

    // 2D bridge: the central slice as a terrain (height = HU). Cutting it
    // horizontally at height(t) gives the HU = t isocontours, exactly as the
    // torus lesson cuts y = t.
    const auto terrain = intensityTerrain(volume, 12);
    require(terrain.mesh.vertices.size() == terrain.voxels.size() &&
                !terrain.mesh.triangles.empty(),
            "Terrain must keep one vertex per in-domain slice voxel");
    for (unsigned i = 0; i < terrain.voxels.size(); ++i) {
      const unsigned id = terrain.voxels[i];
      require(volume.mask[id] && volume.coordinates(id).z == 12,
              "Terrain vertex left the central slice domain");
      require(std::abs(terrain.mesh.vertices[i].position.y -
                       terrain.height(volume.scalar[id])) < 1e-5f,
              "Terrain height must be the voxel HU");
    }
    require(terrain.height(20) < terrain.height(60) &&
                terrain.height(60) < terrain.height(90),
            "Higher HU must be higher terrain");
    for (auto test : {std::pair<float, unsigned>{24, 1}, {40, 2}, {59, 2},
                      {65, 1}}) {
      const auto level = extractLevelSet(terrain.mesh, terrain.height(test.first));
      require(level.components == test.second,
              "Terrain cut must show one isocontour per sublevel component");
    }

    // The lesson text follows the computed events, not hand-made thresholds.
    std::set<float> starts;
    for (float t : {19.f, 20.f, 22.f, 25.f, 40.f, 60.f, 75.f, 90.f}) {
      const auto &step = huLessonStep(t);
      require(step.from <= t, "Lesson step starts after its threshold");
      require(step.components == sublevelState(volume, t).components,
              "Lesson step disagrees with the voxel sweep");
      if (t >= 20) starts.insert(step.from);
    }
    require(starts == events, "Lesson steps must start at the tree events");
    std::cout << "PASS synthetic HU lesson: 0 -> 1 -> 2 -> 1 components, "
                 "20/25/60/90 events, profile, terrain and native ROI coverage\n";
  } catch (const std::exception &e) {
    std::cerr << "FAIL: " << e.what() << '\n';
    return 1;
  }
}
