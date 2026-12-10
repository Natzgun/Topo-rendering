// Production point lookup: skew-binary jump pointers (Myers) give O(log n)
// ancestor searches; results must equal the exact global band lookup.
#include "topology/medical/TrilinearContourTree.hpp"
#include <iostream>
#include <map>
#include <random>
#include <stdexcept>
#include <string>

using namespace topology;
namespace {
void require(bool condition, const std::string &message) {
  if (!condition) throw std::runtime_error(message);
}
void jumpInvariants(const TrilinearContourTree &tree) {
  const auto &parent = tree.lookupParent, &depth = tree.lookupDepth, &jump = tree.lookupJump;
  require(jump.size() == tree.nodes.size(), "Missing jump pointers");
  for (unsigned v = 0; v < jump.size(); ++v) {
    if (parent[v] == v) { require(jump[v] == v, "Root must jump to itself"); continue; }
    const unsigned p = parent[v];
    // Myers' rule: jump far when the parent's two jumps span equal depths.
    const bool far = depth[p] - depth[jump[p]] == depth[jump[p]] - depth[jump[jump[p]]];
    require(jump[v] == (far ? jump[jump[p]] : p), "Jump pointer breaks the skew-binary rule");
    unsigned u = v;
    while (u != jump[v] && parent[u] != u) u = parent[u];
    require(u == jump[v], "Jump pointer is not an ancestor");
  }
}
void check(const MedicalVolume &source, unsigned points, const std::string &name) {
  const auto production = trilinearProductionTree(source);
  const auto reference = trilinearContourTree(TrilinearField(source));
  jumpInvariants(production);
  std::map<std::pair<int, unsigned>, std::pair<int, unsigned>> forward, backward;
  std::mt19937_64 random(17);
  const auto d = glm::dvec3(source.dimensions - 1);
  for (unsigned i = 0; i < points; ++i) {
    glm::dvec3 p(std::uniform_real_distribution<double>(0, d.x)(random),
                 std::uniform_real_distribution<double>(0, d.y)(random),
                 std::uniform_real_distribution<double>(0, d.z)(random));
    if (i % 3 == 0) p = glm::floor(p);       // Native vertices and plateaus.
    if (i % 3 == 1) p = glm::floor(p*2.)/2.; // Faces and cell centres.
    const auto a = trilinearProductionSample(production, p);
    const auto b = trilinearTreeSample(reference, TrilinearField(source), p);
    require(a.value == b.value && a.region.kind == b.region.kind, name + ": lookup kind/value differs");
    const auto from = std::make_pair(int(a.region.kind), a.region.index);
    const auto to = std::make_pair(int(b.region.kind), b.region.index);
    const auto x = forward.emplace(from, to), y = backward.emplace(to, from);
    require((x.second || x.first->second == to) && (y.second || y.first->second == from),
            name + ": lookup partitions differ");
  }
}
template <class F> MedicalVolume random(glm::ivec3 dimensions, unsigned seed, F value) {
  MedicalVolume source;
  source.dimensions = dimensions;
  unsigned state = seed;
  for (int i = 0; i < dimensions.x*dimensions.y*dimensions.z; ++i) {
    state = state*1664525u + 1013904223u;
    source.density.push_back(value(state >> 8));
  }
  return source;
}
} // namespace
int main() {
  try {
    for (unsigned seed = 1; seed < 4; ++seed) {
      check(random({6, 5, 4}, seed, [](unsigned s) { return float(int(s % 41) - 20); }), 300, "noise");
      check(random({5, 5, 4}, seed, [](unsigned s) { return float(int(s % 3)); }), 300, "plateaus");
      check(random({5, 4, 4}, seed, [](unsigned s) { return float(s % 1000)*.0137f - 6.f; }), 300, "denoised");
    }
    // A long monotone staircase of nested peaks gives a deep lookup tree.
    MedicalVolume stairs;
    stairs.dimensions = {40, 3, 3};
    for (int z = 0; z < 3; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 40; ++x)
      stairs.density.push_back(y == 1 && z == 1 ? float(x % 2 ? x : -x) : 0.f);
    check(stairs, 400, "stairs");
    std::cout << "PASS production lookup with jump pointers equals the exact band lookup\n";
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
}
