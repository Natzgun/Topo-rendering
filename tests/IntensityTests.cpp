#include "topology/medical/IntensityExample.hpp"
#include "topology/medical/VolumeTopology.hpp"
#include <algorithm>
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
    std::cout << "PASS synthetic HU lesson: 0 -> 1 -> 2 -> 1 components, "
                 "20/25/60/90 events and native ROI coverage\n";
  } catch (const std::exception &e) {
    std::cerr << "FAIL: " << e.what() << '\n';
    return 1;
  }
}
