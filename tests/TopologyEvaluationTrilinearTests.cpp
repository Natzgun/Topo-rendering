// WP3 test 9: discrete 6-connected subtrees agree with the exact trilinear
// contour tree when the pass between maxima lies on a grid line.
#include "topology/medical/TopologyEvaluation.hpp"
#include "topology/medical/TrilinearExploration.hpp"
#include "topology/medical/TrilinearContourTree.hpp"
#include <algorithm>
#include <cmath>
#include <deque>
#include <iostream>
#include <string>

using namespace topology;
namespace {
int failures = 0;
void check(bool condition, const std::string &message) {
  if (!condition) {
    ++failures;
    std::cerr << "FAIL: " << message << '\n';
  }
}
} // namespace

int main() {
  const glm::ivec3 d{24, 15, 15};
  MedicalVolume volume;
  volume.dimensions = d;
  volume.voxelToPatient = glm::mat4(1);
  const auto id = [&](int x, int y, int z) { return unsigned((z * d.y + y) * d.x + x); };
  volume.density.resize(std::size_t(d.x) * d.y * d.z);
  const glm::vec3 high{6, 7, 7}, low{17, 7, 7};
  for (int z = 0; z < d.z; ++z)
    for (int y = 0; y < d.y; ++y)
      for (int x = 0; x < d.x; ++x) {
        const glm::vec3 p(x, y, z);
        const auto bump = [&](glm::vec3 c, float height) { return height * std::exp(-glm::dot(p - c, p - c) / 10.f); };
        // A tiny tilt breaks ties without creating extra interior extrema.
        volume.density[id(x, y, z)] = bump(high, 100) + bump(low, 80) + 1e-3f * float(x + 2 * y + 3 * z);
      }
  const auto peak = id(17, 7, 7);

  // Discrete: the low peak's branch plus descendants (persistence criterion).
  const EvaluationGrid grid{d, &volume.density};
  const auto tree = buildMergeTree(grid, 1);
  const auto h = branchHierarchy(tree, BranchCriterion::Persistence);
  const auto branch = h.owner(tree, peak);
  check(h.branches[branch].extremum == peak && int(branch) != int(h.root), "the low peak owns a non-root branch");
  std::vector<unsigned> discrete;
  for (unsigned v = 0; v < volume.density.size(); ++v)
    for (int b = int(h.owner(tree, v)); b >= 0; b = h.branches[b].parent)
      if (unsigned(b) == branch) { discrete.push_back(v); break; }

  // Brute force: the component of {f > s} that contains the peak.
  const float saddle = h.branches[branch].death;
  std::vector<char> seen(volume.density.size());
  std::deque<unsigned> queue{peak};
  seen[peak] = 1;
  std::vector<unsigned> component;
  while (!queue.empty()) {
    const auto v = queue.front();
    queue.pop_front();
    component.push_back(v);
    const glm::ivec3 p(v % d.x, (v / d.x) % d.y, v / (d.x * d.y));
    for (int a = 0; a < 3; ++a)
      for (int s : {-1, 1}) {
        auto q = p;
        q[a] += s;
        if (q[a] < 0 || q[a] >= d[a]) continue;
        const auto w = id(q.x, q.y, q.z);
        if (!seen[w] && volume.density[w] > saddle) seen[w] = 1, queue.push_back(w);
      }
  }
  std::sort(component.begin(), component.end());
  check(discrete == component, "the discrete subtree is the connected superlevel component at the saddle");

  // Exact trilinear: the branch owning the same peak, with descendants.
  const auto trilinear = trilinearProductionTree(volume);
  const TrilinearExploration exploration(trilinear, volume, volume.density.size());
  const auto native = exploration.selectNative(exploration.nativeBranch.at(peak), true);
  check(!native.empty() && native == component,
        "trilinear subtree samples equal the discrete subtree (" + std::to_string(native.size()) + " vs " +
            std::to_string(component.size()) + " samples)");

  if (failures) return 1;
  std::cout << "PASS discrete and trilinear subtrees agree on a grid-aligned pass (" << component.size()
            << " samples)\n";
  return 0;
}
