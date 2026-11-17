#include "topology/medical/TrilinearExploration.hpp"
#include "topology/graphics/BranchTransfer.hpp"
#include <iostream>
#include <numeric>
#include <stdexcept>
using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition) throw std::runtime_error(message);
}
template <class F> MedicalVolume volume(glm::ivec3 dims, F f) {
  MedicalVolume result; result.dimensions = dims;
  for (int z = 0; z < dims.z; ++z)
    for (int y = 0; y < dims.y; ++y)
      for (int x = 0; x < dims.x; ++x) result.density.push_back(f(glm::dvec3(x, y, z)));
  return result;
}
void deepSelectionTests(TrilinearExploration exploration) {
  // Isolate selection from exact-tree construction to exercise a deep forest.
  constexpr unsigned depth = 2048;
  exploration.hierarchy.branches.assign(depth + 1, {});
  for (unsigned i = 0; i + 1 < depth; ++i)
    exploration.hierarchy.branches[i].parent = i + 1;
  exploration.nativeBranch.resize(2 * (depth + 1));
  for (unsigned i = 0; i < exploration.nativeBranch.size(); ++i)
    exploration.nativeBranch[i] = i / 2;
  for (unsigned branch : {0u, depth / 2, depth - 1, depth}) {
    require(exploration.selectNative(branch, false) ==
                std::vector<unsigned>{2 * branch, 2 * branch + 1},
            "Exclusive selection must contain only the branch's native samples");
    std::vector<unsigned> expected(branch < depth ? 2 * (branch + 1) : 2);
    std::iota(expected.begin(), expected.end(), branch < depth ? 0 : 2 * depth);
    require(exploration.selectNative(branch) == expected,
            "Deep subtree selection must preserve order and exclude other roots");
  }
  bool refused = false;
  try { exploration.selectNative(depth + 1); }
  catch (const std::out_of_range &) { refused = true; }
  require(refused, "Invalid selection branch must be rejected");
}
void constructionTests() {
  const auto data = volume({9, 3, 3}, [](glm::dvec3 p) {
    if (p.y != 1 || p.z != 1) return 0.;
    if (p.x == 1) return 6.;
    return p.x >= 3 && p.x <= 7 ? p.x - 2 : 0.;
  });
  const auto tree = trilinearContourTree(TrilinearField(data));
  const TrilinearExploration persistence(tree, data);
  const auto firstHeight = [&](const TrilinearExploration &e) {
    return tree.nodes[e.hierarchy.branches.front().extremum].value.a.convert_to<double>();
  };
  require(firstHeight(persistence) == 5, "Persistence should prune the shorter, broad peak first");
  for (auto criterion : {TrilinearBranchCriterion::SampleSupportVolume,
                         TrilinearBranchCriterion::SampleSupportHypervolume}) {
    const TrilinearExploration geometric(tree, data, 1000000, {}, criterion);
    require(firstHeight(geometric) == 6 && geometric.constructionCriterion == criterion,
            "Geometric priority must prune the narrow tall peak before the broad shorter peak");
    require(geometric.hierarchy.branches.front().pruningPriority ==
                (criterion == TrilinearBranchCriterion::SampleSupportVolume ? 1 : 6),
            "Directional support cost disagrees with independent hand-integrated native weights");
    require(geometric.hierarchy.branches.front().persistence == 6,
            "Geometric cost must not replace HU persistence");
    require(geometric.domainVolumeMm3 == persistence.domainVolumeMm3 &&
                geometric.selectNative(geometric.hierarchy.branches.size() - 1).size() == data.density.size(),
            "Changing hierarchy must preserve the original domain and full native partition");
  }
}
}
int main() {
  try {
    constructionTests();
    auto linear = volume({3, 2, 2}, [](glm::dvec3 p) { return p.x; });
    linear.voxelToPatient[0][0] = -2; linear.voxelToPatient[1][1] = 3;
    linear.voxelToPatient[2][2] = 5; linear.voxelToPatient[1][0] = 1;
    const auto interval = trilinearContourTree(TrilinearField(linear));
    const TrilinearExploration one(interval, linear);
    require(one.measures.size() == 1 && one.domainVolumeMm3 == 60 &&
                one.measures[0].ownVolumeMm3 == 60 && one.measures[0].subtreeVolumeMm3 == 60 &&
                one.measures[0].persistenceHu == 2 && one.measures[0].ownHypervolumeHuMm3 == 60,
            "Physical affine/support weights or scalar measures are wrong");
    const auto peaks = volume({5, 3, 3}, [](glm::dvec3 p) {
      return p.y == 1 && p.z == 1 && (p.x == 1 || p.x == 3) ? 1. : 0.;
    });
    const auto tree = trilinearContourTree(TrilinearField(peaks));
    TrilinearExploration exploration(tree, peaks);
    deepSelectionTests(exploration);
    require(exploration.measures.size() == 2, "Fork needs two hierarchical branches");
    unsigned child = 0;
    while (exploration.hierarchy.branches[child].parent < 0) ++child;
    const unsigned parent = exploration.parentOrSelf(child);
    require(exploration.parentOrSelf(parent) == parent &&
                exploration.selectNative(child).size() == 1 &&
                exploration.selectNative(parent).size() == peaks.density.size(),
            "Branch parent selection did not expand the region");
    long double total = 0;
    for (const auto &m : exploration.measures) total += m.ownVolumeMm3;
    require(total == exploration.domainVolumeMm3 && total == 16 &&
                exploration.measures[child].subtreeVolumeMm3 == 1 &&
                exploration.measures[parent].subtreeVolumeMm3 == 16,
            "Exclusive regions do not partition physical sample support");
    BranchTransfer transfer(exploration.hierarchy);
    transfer.overrides[child] = TransferFunction{};
    transfer.overrides[parent] = TransferFunction::softTissue();
    for (auto criterion : {TrilinearBranchCriterion::SampleSupportVolume,
                           TrilinearBranchCriterion::SampleSupportHypervolume}) {
      transfer.representative = exploration.representatives(criterion, 2);
      require(transfer.source(child, exploration.hierarchy) == int(parent),
              "Collapsed branch did not inherit visible ancestor TF");
    }
    transfer.representative = exploration.representatives(TrilinearBranchCriterion::Persistence, 0);
    require(transfer.source(child, exploration.hierarchy) == int(child),
            "Restoring detail erased child TF override");
    std::vector<unsigned> nodeIds, branchIds;
    const auto display = exploration.hierarchy.display(trilinearOrderingGraph(tree),
        exploration.representatives(TrilinearBranchCriterion::SampleSupportVolume, 2), nodeIds, branchIds);
    require(display.cycleRank() == 0 && display.edges.size() == 1,
            "Simplified display did not preserve a parent branch");
    bool refused = false;
    try { TrilinearExploration limited(tree, peaks, 0); }
    catch (const std::length_error &) { refused = true; }
    require(refused, "Metric work budget ignored");
    std::cout << "PASS branch hierarchy, HU persistence, support measures, parent selection and TF inheritance\n";
  } catch (const std::exception &error) { std::cerr << "FAIL: " << error.what() << '\n'; return 1; }
}
