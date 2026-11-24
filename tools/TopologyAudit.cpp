#include "topology/medical/VolumeTopology.hpp"
#include <algorithm>
#include <iostream>
#include <stdexcept>

using namespace topology;
namespace {
void verify(const OrganVolume &v, const Graph &graph, const char *name) {
  std::vector<unsigned> coverage(v.count);
  unsigned superarcs = 0;
  for (const auto &node : graph.nodes) {
    superarcs += node.interval == GraphNode::superarcRegionInterval;
    for (auto id : node.members) ++coverage.at(id);
  }
  if (graph.componentCount() != 1 ||
      !std::all_of(coverage.begin(), coverage.end(), [](unsigned count) { return count == 1; }))
    throw std::runtime_error("TTK output did not partition the rectangular grid");
  std::cout << name << ": critical_points=" << graph.nodes.size() - superarcs
            << " superarcs=" << superarcs << " cycle_rank=" << graph.cycleRank() << '\n';
}
void audit(const OrganVolume &v) {
  std::cout << "samples=" << v.count << " scalar_min=" << v.minimum
            << " scalar_max=" << v.maximum << '\n';
  verify(v, volumeMergeTree(v), "TTK merge");
  verify(v, volumeMergeTree(v, true), "TTK split");
  verify(v, volumeContourTreePL(v), "TTK contour tree");
}
OrganVolume example() {
  OrganVolume v;
  v.dimensions = {2, 2, 2};
  v.density = {0, 1, 3, 2, 4, 5, 7, 6};
  v.mask.assign(v.density.size(), 1);
  v.count = v.density.size();
  v.setField(ScalarField::Hounsfield);
  return v;
}
} // namespace
int main(int argc, char **argv) {
  try {
    if (argc == 1) audit(example());
    else {
      if (argc != 4 || (std::string(argv[3]) != "hu" && std::string(argv[3]) != "height"))
        throw std::invalid_argument("Usage: topology_audit [DATASET LABEL hu|height]");
      const auto source = loadMedicalVolume(argv[1]);
      const int label = std::stoi(argv[2]);
      audit(cropRectangularVolume(source, organVolumeBox(source, label, 0),
          std::string(argv[3]) == "hu" ? ScalarField::Hounsfield : ScalarField::SuperiorHeight));
    }
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "FAIL: " << e.what() << '\n';
    return 1;
  }
}
