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
void check(const MedicalVolume &source) {
  const auto production = trilinearProductionTree(source);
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
