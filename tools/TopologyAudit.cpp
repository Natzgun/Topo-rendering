#include "topology/medical/VolumeTopology.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace topology;
namespace {
// Independent flood fill, not the production union-find sweep.
unsigned referenceComponents(const OrganVolume &v, float level, bool descending) {
  std::vector<uint8_t> active(v.mask.size());
  for (unsigned i = 0; i < active.size(); ++i)
    active[i] = v.mask[i] && (descending ? v.scalar[i] >= level : v.scalar[i] <= level);
  unsigned count = 0;
  std::vector<unsigned> queue;
  for (unsigned seed = 0; seed < active.size(); ++seed) {
    if (!active[seed]) continue;
    ++count;
    queue.assign(1, seed);
    active[seed] = 0;
    for (size_t head = 0; head < queue.size(); ++head)
      v.neighbors(queue[head], [&](unsigned n) {
        if (active[n]) { active[n] = 0; queue.push_back(n); }
      });
  }
  return count;
}
unsigned treeComponents(const Graph &g, float level, bool descending) {
  const auto active = [&](unsigned i) {
    return descending ? g.nodes[i].position.y >= level : g.nodes[i].position.y <= level;
  };
  int count = 0;
  for (unsigned i = 0; i < g.nodes.size(); ++i) count += active(i);
  for (const auto &e : g.edges) count -= active(e.from) && active(e.to);
  if (count < 0) throw std::runtime_error("Invalid forest filtration");
  return static_cast<unsigned>(count);
}
void describe(const char *name, const Graph &g) {
  std::cout << name << ": nodes=" << g.nodes.size() << " edges=" << g.edges.size()
            << " graph_components=" << g.componentCount() << " graph_cycle_rank="
            << g.cycleRank() << '\n';
}
void audit(const OrganVolume &v) {
  std::vector<float> levels;
  for (unsigned i = 0; i < v.mask.size(); ++i)
    if (v.mask[i]) levels.push_back(v.scalar[i]);
  std::sort(levels.begin(), levels.end());
  levels.erase(std::unique(levels.begin(), levels.end()), levels.end());
  const unsigned domainComponents = referenceComponents(v, v.maximum, false);
  std::cout << "voxels=" << v.count << " scalar_min=" << v.minimum
            << " scalar_max=" << v.maximum << " distinct_levels=" << levels.size()
            << " mask_components_6=" << domainComponents << '\n';
  for (bool descending : {false, true}) {
    const auto g = volumeMergeTree(v, descending);
    describe(descending ? "split" : "merge", g);
    if (g.cycleRank() != 0 || g.componentCount() != domainComponents)
      throw std::runtime_error("Forest/domain mismatch");
    unsigned maximum = 0;
    float at = levels.front();
    for (float level : levels) {
      const unsigned expected = referenceComponents(v, level, descending);
      if (treeComponents(g, level, descending) != expected)
        throw std::runtime_error("Forest disagrees with independent flood fill");
      if (expected > maximum) { maximum = expected; at = level; }
    }
    std::cout << "  PASS independent beta0 at all " << levels.size()
              << " thresholds; max_beta0=" << maximum << " first_at=" << at << '\n';
  }
  for (int intervals : {8, 16, 32}) {
    for (float overlap : {.2f, .35f, .45f}) {
      std::cout << "intervals=" << intervals << " overlap=" << overlap << ' ';
      describe("sampled_mapper", volumeMapper(v, intervals, overlap));
    }
    std::cout << "intervals=" << intervals << ' ';
    describe("band_preview_NOT_exact_Reeb", volumeBandGraph(v, intervals));
  }
  std::cout << "Graph cycles are NOT anatomical tunnel counts. HU components are NOT tissue diagnoses.\n";
}
OrganVolume example() {
  OrganVolume v;
  v.dimensions = {2, 2, 1};
  v.density = {0, 1, 3, 2};
  v.mask.assign(4, 1);
  v.count = 4;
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
      std::cout << "dataset=" << argv[1] << " label=" << label
                << " field=" << argv[3] << '\n';
      audit(cropOrgan(source, label, std::string(argv[3]) == "hu"
          ? ScalarField::Hounsfield : ScalarField::SuperiorHeight));
    }
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "FAIL: " << e.what() << '\n';
    return 1;
  }
}
