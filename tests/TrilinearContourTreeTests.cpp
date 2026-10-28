#include "topology/medical/TrilinearContourTree.hpp"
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
        {TrilinearRational(volume.density[i]), 0, 0}) == 0, "Native HU ownership changed height");
  for (std::size_t cut = 1; cut + 1 < tree.cuts.size(); ++cut) {
    unsigned crossings = 0;
    for (const auto &arc : tree.arcs) crossings += arc.cut == cut;
    const auto exact = trilinearBandComponents(TrilinearField(volume), tree.cuts[cut], tree.cuts[cut]);
    require(crossings == exact.count, "Arc crossings do not match contour components");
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
    }
    std::cout << "PASS exact augmented trilinear tree, irrational events and native ownership\n";
  } catch (const std::exception &error) { std::cerr << "FAIL: " << error.what() << '\n'; return 1; }
}
