#include "topology/medical/TrilinearContinuousMeasures.hpp"
#include <iostream>
#include <stdexcept>
using namespace topology;
namespace {
void require(bool condition, const char *message) { if (!condition) throw std::runtime_error(message); }
}
int main() {
  try {
    MedicalVolume peaks; peaks.dimensions = {5, 3, 3};
    for (int z = 0; z < 3; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 5; ++x)
      peaks.density.push_back(y == 1 && z == 1 && (x == 1 || x == 3) ? 1 : 0);
    const auto tree = trilinearContourTree(TrilinearField(peaks));
    const TrilinearExploration exploration(tree, peaks);
    const auto exact = trilinearContinuousMeasures(tree, exploration, peaks);
    const auto production = trilinearProductionTree(peaks);
    const TrilinearExploration productionExploration(production, peaks);
    const auto productionContinuous = trilinearContinuousMeasures(production, productionExploration, peaks);
    unsigned productionChild = 0;
    while (productionExploration.hierarchy.branches[productionChild].parent < 0) ++productionChild;
    require(productionContinuous.converged && productionContinuous.unresolvedVolumeMm3 == 0 &&
                productionContinuous.branches[productionChild].ownVolume.lower == 8 &&
                productionContinuous.branches[productionChild].ownVolume.upper == 8 &&
                compareTrilinearCriticalValues(productionContinuous.branches[productionChild].ownHypervolume.lower,
                                               {1, 0, 0}) == 0,
            "Production Algorithm 1 ownership changed continuous geometric measures");
    unsigned child = 0;
    while (exploration.hierarchy.branches[child].parent < 0) ++child;
    const unsigned root = exploration.parentOrSelf(child);
    require(exact.converged && exact.unresolvedVolumeMm3 == 0 &&
                exact.branches[child].ownVolume.lower == 8 && exact.branches[child].ownVolume.upper == 8 &&
                exploration.measures[child].ownVolumeMm3 == 1,
            "Continuous volume was confused with native-support quadrature");
    require(exact.branches[root].subtreeVolume.lower == 16 &&
                compareTrilinearCriticalValues(exact.branches[child].ownHypervolume.lower, {1, 0, 0}) == 0 &&
                compareTrilinearCriticalValues(exact.branches[root].subtreeHypervolume.lower, {14, 0, 0}) == 0,
            "Exact integral or ancestor baseline is incorrect");
    TrilinearMeasureLimits zero; zero.maxBoxes = 0;
    const auto unknown = trilinearContinuousMeasures(tree, exploration, peaks, zero);
    require(!unknown.converged && unknown.unresolvedVolumeMm3 == 16 &&
                unknown.branches[child].ownVolume.lower == 0 && unknown.branches[child].ownVolume.upper == 16,
            "Unprocessed volume was silently discarded");
    require(trilinearContinuousRepresentatives(exploration, unknown,
        TrilinearContinuousCriterion::Volume, 9)[child] == child,
        "An uncertain potentially large branch was hidden");
    require(trilinearContinuousRepresentatives(exploration, exact,
        TrilinearContinuousCriterion::Volume, 9)[child] == root &&
        trilinearContinuousRepresentatives(exploration, exact,
        TrilinearContinuousCriterion::Volume, 2)[child] == child &&
        trilinearContinuousRepresentatives(exploration, exact,
        TrilinearContinuousCriterion::Hypervolume, 2)[child] == root,
        "Continuous criterion thresholds do not respect exact physical measures");
    peaks.voxelToPatient[0][0] = -2; peaks.voxelToPatient[1][1] = 3; peaks.voxelToPatient[2][2] = 5;
    peaks.voxelToPatient[1][0] = 1;
    const TrilinearExploration physical(tree, peaks);
    const auto scaled = trilinearContinuousMeasures(tree, physical, peaks);
    require(scaled.domainVolumeMm3 == 480 && scaled.branches[child].ownVolume.lower == 240,
            "Exact patient-space Jacobian is wrong");
    MedicalVolume saddle; saddle.dimensions = {2, 2, 2};
    for (int i = 0; i < 8; ++i) {
      const glm::dvec3 p = glm::dvec3(i & 1, (i >> 1) & 1, (i >> 2) & 1) - .5;
      saddle.density.push_back(p.x*p.y*p.z - .125*(p.x + p.y + p.z));
    }
    const auto saddleTree = trilinearContourTree(TrilinearField(saddle));
    const TrilinearExploration saddleBranches(saddleTree, saddle);
    TrilinearMeasureLimits budget; budget.maxBoxes = 8; budget.maxDepth = 12;
    const auto coarse = trilinearContinuousMeasures(saddleTree, saddleBranches, saddle, budget);
    budget.maxBoxes = 128;
    const auto fine = trilinearContinuousMeasures(saddleTree, saddleBranches, saddle, budget);
    require(fine.unresolvedVolumeMm3 <= coarse.unresolvedVolumeMm3 && fine.unresolvedVolumeMm3 > 0,
            "Refinement lost uncertainty or claimed false exactness");
    TrilinearRational assigned = 0;
    for (const auto &measure : fine.branches) {
      assigned += measure.ownVolume.lower;
      require(measure.ownVolume.lower <= measure.ownVolume.upper &&
                  compareTrilinearCriticalValues(measure.ownHypervolume.lower, measure.ownHypervolume.upper) <= 0,
              "Continuous measure bounds are reversed");
    }
    require(assigned + fine.unresolvedVolumeMm3 == 1, "Refinement did not conserve continuous volume");
    std::cout << "PASS exact continuous branch volume/hypervolume and explicit uncertainty\n";
  } catch (const std::exception &error) { std::cerr << "FAIL: " << error.what() << '\n'; return 1; }
}
