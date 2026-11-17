#include "topology/medical/TrilinearExploration.hpp"
#include "../src/medical/TrilinearExact.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition) throw std::runtime_error(message);
}
void checkDirectionalOracle(const TrilinearContourTree &tree, const MedicalVolume &source) {
  for (auto criterion : {TrilinearBranchCriterion::SampleSupportVolume,
                         TrilinearBranchCriterion::SampleSupportHypervolume}) {
    const TrilinearExploration exploration(tree, source, 1000000, {}, criterion);
    for (const auto &branch : exploration.hierarchy.branches) {
      if (branch.arcs.empty()) continue;
      // Independent flood on the ORIGINAL tree after removing the arc incident
      // to the attachment. No hierarchy aggregation or directional cost tables.
      unsigned cut = tree.arcs.size(), seed = 0;
      for (unsigned e : branch.arcs) {
        const auto &arc = tree.arcs[e];
        if (arc.from == branch.saddle || arc.to == branch.saddle) {
          cut = e; seed = arc.from == branch.saddle ? arc.to : arc.from; break;
        }
      }
      require(cut < tree.arcs.size(), "Branch path must reach its attachment");
      std::vector<bool> reached(tree.nodes.size());
      std::vector<unsigned> pending{seed}; reached[seed] = true;
      while (!pending.empty()) {
        const unsigned n = pending.back(); pending.pop_back();
        for (unsigned e = 0; e < tree.arcs.size(); ++e) if (e != cut) {
          const auto &arc = tree.arcs[e];
          if (arc.from != n && arc.to != n) continue;
          const unsigned other = arc.from == n ? arc.to : arc.from;
          if (!reached[other]) { reached[other] = true; pending.push_back(other); }
        }
      }
      const auto &v = tree.nodes[branch.saddle].value;
      const long double h = v.a.convert_to<long double>() +
          v.b.convert_to<long double>()*std::sqrt(v.d.convert_to<long double>());
      long double expected = 0;
      const auto d = source.dimensions;
      for (unsigned i = 0; i < source.density.size(); ++i) {
        const auto r = tree.vertexRegions[i];
        const bool inside = r.kind == ContourRegion::Kind::Node ? reached[r.index]
            : r.index == cut || reached[tree.arcs[r.index].from];
        if (!inside) continue;
        long double w = std::abs(glm::determinant(glm::dmat3(source.voxelToPatient)));
        const int p[]{int(i % d.x), int((i/d.x) % d.y), int(i/(std::size_t(d.x)*d.y))};
        for (int a = 0; a < 3; ++a) if (!p[a] || p[a] == d[a] - 1) w /= 2;
        expected += criterion == TrilinearBranchCriterion::SampleSupportVolume
            ? w : w*(source.density[i] - h);
      }
      require(std::abs(branch.pruningPriority - std::abs(expected)) < 1e-9L,
              "Inherited directional priority disagrees with original-tree cut flood oracle");
    }
  }
}
void check(const MedicalVolume &source) {
  const auto production = trilinearProductionTree(source);
  checkDirectionalOracle(production, source);
  const TrilinearExploration fast(production, source);
  auto rounded = production;
  for (auto &node : rounded.nodes) node.batch = 16777217;
  require(TrilinearExploration(rounded, source).nativeBranch == fast.nativeBranch,
          "Rounded display ranks changed exact branch ordering");
  auto reference = production;
  reference.nativeSource = nullptr;
  for (unsigned i = 0; i < source.density.size(); ++i) {
    reference.complex.vertexNodes.push_back(i);
    reference.complex.nodes.push_back({{detail::binary(source.density[i]), 0, 0}, 0, 0});
  }
  const TrilinearExploration direct(reference, source);
  require(fast.nativeBranch == direct.nativeBranch, "Fast measures changed native branch ownership");
  for (unsigned b = 0; b < fast.measures.size(); ++b) {
    const auto &a = fast.measures[b], &r = direct.measures[b];
    require(std::abs(a.ownVolumeMm3 - r.ownVolumeMm3) < 1e-10L &&
                std::abs(a.subtreeVolumeMm3 - r.subtreeVolumeMm3) < 1e-10L &&
                std::abs(a.ownHypervolumeHuMm3 - r.ownHypervolumeHuMm3) < 1e-9L &&
                std::abs(a.subtreeHypervolumeHuMm3 - r.subtreeHypervolumeHuMm3) < 1e-9L,
            "Fenwick subtree measures disagree with direct ancestor accumulation");
  }
}
} // namespace
int main() {
  try {
    for (unsigned code = 0; code < 256; ++code) {
      MedicalVolume source; source.dimensions = {2, 2, 2};
      for (unsigned i = 0; i < 8; ++i) source.density.push_back((code >> i) & 1);
      check(source);
    }
    for (int axis = 0; axis < 3; ++axis) for (unsigned seed = 0; seed < 8; ++seed) {
      MedicalVolume source; source.dimensions = {2, 2, 2}; source.dimensions[axis] = 3;
      unsigned state = 1847u + seed*83u;
      for (unsigned i = 0; i < 12; ++i) {
        state = state*1664525u + 1013904223u;
        source.density.push_back(int((state >> 16) % 7) - 3);
      }
      check(source);
    }
    MedicalVolume constant; constant.dimensions = {3, 3, 3}; constant.density.assign(27, -1024);
    check(constant);
    MedicalVolume fractional; fractional.dimensions = {3, 2, 2};
    fractional.density = {-.375f, .125f, .875f, .625f, -.625f, .25f,
                          .75f, -.25f, -.125f, .5f, -.875f, .375f};
    fractional.voxelToPatient[0][0] = -2;
    fractional.voxelToPatient[1][1] = 3;
    fractional.voxelToPatient[2][2] = 5;
    fractional.voxelToPatient[1][0] = 1;
    check(fractional);
    const auto tree = trilinearProductionTree(constant);
    TrilinearBuildOptions options;
    options.cancelled = [] { return true; };
    bool cancelled = false;
    try { TrilinearExploration interrupted(tree, constant, 1000, options); }
    catch (const TrilinearBuildCancelled &) { cancelled = true; }
    require(cancelled, "Branch hierarchy construction ignored cancellation");
    std::cout << "PASS native subtree estimates, exact branch ordering and nonquantized fractional HU\n";
  } catch (const std::exception &error) { std::cerr << error.what() << '\n'; return 1; }
}
