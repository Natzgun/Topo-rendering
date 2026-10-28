#include "topology/medical/TrilinearContourTree.hpp"
#include "../src/medical/TrilinearExact.hpp"
#include <iostream>
#include <stdexcept>
using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition) throw std::runtime_error(message);
}
template <class F> MedicalVolume volume(glm::ivec3 dims, F f) {
  MedicalVolume result;
  result.dimensions = dims;
  for (int z = 0; z < dims.z; ++z)
    for (int y = 0; y < dims.y; ++y)
      for (int x = 0; x < dims.x; ++x)
        result.density.push_back(f(glm::dvec3(x, y, z)));
  return result;
}
void validate(const MedicalVolume &volume, const TrilinearContourComplex &tree) {
  require(tree.arcs.size() + 1 == tree.nodes.size(), "Not a tree");
  require(tree.vertexNodes.size() == volume.density.size(), "Native vertices lost");
  for (std::size_t i = 0; i < volume.density.size(); ++i)
    require(compareTrilinearCriticalValues(tree.nodes[tree.vertexNodes[i]].value,
        {detail::binary(volume.density[i]), 0, 0}) == 0, "Native HU ownership changed height");
  for (std::size_t cut = 1; cut + 1 < tree.cuts.size(); ++cut) {
    unsigned crossings = 0;
    for (const auto &arc : tree.arcs) crossings += arc.cut == cut;
    const auto exact = trilinearBandComponents(TrilinearField(volume), tree.cuts[cut], tree.cuts[cut]);
    require(crossings == exact.count, "Arc crossings do not match contour components");
  }
}
void independentCuts(const MedicalVolume &volume, const TrilinearContourTree &tree) {
  for (double level : {-.625, -.125, .125, .625}) {
    const TrilinearCriticalValue value{detail::binary(level), 0, 0};
    bool critical = false;
    for (const auto &height : tree.complex.heights)
      critical |= compareTrilinearCriticalValues(height, value) == 0;
    if (critical) continue;
    unsigned crossings = 0;
    for (const auto &arc : tree.arcs)
      crossings += compareTrilinearCriticalValues(tree.nodes[arc.from].value, value) < 0 &&
                   compareTrilinearCriticalValues(value, tree.nodes[arc.to].value) < 0;
    const auto exact = trilinearLevelConnectivity(TrilinearField(volume).cell({0, 0, 0}), level);
    require(crossings == exact.count, "Reduced arcs disagree with independent isosurface solver");
  }
}
} // namespace
int main() {
  try {
    for (const auto &source : {
        volume({2, 2, 2}, [](glm::dvec3) { return 7.; }),
        volume({3, 2, 2}, [](glm::dvec3 p) { return p.x; }),
        volume({2, 2, 2}, [](glm::dvec3 p) {
          p -= .5; return p.x*p.y*p.z - .125*(p.x + p.y + p.z);
        }),
        volume({5, 3, 3}, [](glm::dvec3 p) {
          return p.y == 1 && p.z == 1 && (p.x == 1 || p.x == 3) ? 1. : 0.;
        })}) {
      const auto tree = trilinearContourComplex(TrilinearField(source));
      validate(source, tree);
      const auto reduced = trilinearContourTree(TrilinearField(source));
      require(reduced.arcs.size() + 1 == reduced.nodes.size() &&
                  reduced.vertexRegions.size() == source.density.size(),
              "Reduction lost tree or native ownership");
      for (const auto &region : reduced.vertexRegions)
        require(region.kind != ContourRegion::Kind::Outside, "Native sample has no reduced owner");
    }
    const auto plane = volume({2, 2, 2}, [](glm::dvec3 p) { return p.x; });
    const auto linear = volume({3, 2, 2}, [](glm::dvec3 p) { return p.x; });
    const auto interval = trilinearContourTree(TrilinearField(linear));
    require(interval.nodes.size() == 2 && interval.arcs.size() == 1 &&
                interval.vertexRegions[1].kind == ContourRegion::Kind::Arc,
            "Regular native sample did not become open-arc ownership");
    const auto inside = trilinearTreeSample(interval, TrilinearField(linear), {.375, .75, .25});
    require(inside.region.kind == ContourRegion::Kind::Arc && inside.value == TrilinearRational(3, 8),
            "Continuous trilinear lookup changed value/region");
    require(trilinearTreeSample(interval, TrilinearField(linear), {-1, 0, 0}).region.kind ==
                ContourRegion::Kind::Outside, "Lookup extrapolated outside the CT");
    const auto peaks = volume({5, 3, 3}, [](glm::dvec3 p) {
      return p.y == 1 && p.z == 1 && (p.x == 1 || p.x == 3) ? 1. : 0.;
    });
    const auto fork = trilinearContourTree(TrilinearField(peaks));
    const auto left = trilinearTreeSample(fork, TrilinearField(peaks), {1, .5, 1});
    const auto right = trilinearTreeSample(fork, TrilinearField(peaks), {3, .5, 1});
    require(left.value == right.value && left.region.kind == ContourRegion::Kind::Arc &&
                right.region.kind == ContourRegion::Kind::Arc && left.region.index != right.region.index,
            "Same-valued disconnected contours received one owner");
    for (unsigned x = 0; x < 5; ++x) {
      const auto sample = trilinearTreeSample(fork, TrilinearField(peaks), {double(x), 1, 1});
      const auto native = fork.vertexRegions[(1*3 + 1)*5 + x];
      require(sample.region.kind == native.kind && sample.region.index == native.index,
              "Continuous and native ownership disagree");
    }
    TrilinearTreeLimits limits;
    limits.maxCellVisits = 0;
    bool refused = false;
    try { trilinearContourComplex(TrilinearField(plane), limits); }
    catch (const std::length_error &) { refused = true; }
    require(refused, "Visit budget ignored");
    for (unsigned code = 0; code < 256; ++code) {
      MedicalVolume binary;
      binary.dimensions = {2, 2, 2};
      for (unsigned i = 0; i < 8; ++i) binary.density.push_back((code >> i) & 1);
      const auto tree = trilinearContourTree(TrilinearField(binary));
      validate(binary, tree.complex);
      require(tree.arcs.size() + 1 == tree.nodes.size(), "Binary corpus reduction is not a tree");
      independentCuts(binary, tree);
    }
    unsigned state = 2806;
    for (unsigned trial = 0; trial < 8; ++trial) {
      MedicalVolume source; source.dimensions = {2, 2, 2};
      for (int i = 0; i < 8; ++i) {
        state = state*1664525u + 1013904223u;
        source.density.push_back(int((state >> 16) % 7) - 3);
      }
      const auto tree = trilinearContourTree(TrilinearField(source));
      validate(source, tree.complex); independentCuts(source, tree);
    }
    std::cout << "PASS exact augmented trilinear tree, irrational events and native ownership\n";
  } catch (const std::exception &error) { std::cerr << "FAIL: " << error.what() << '\n'; return 1; }
}
