#include "topology/medical/TrilinearLevelComponents.hpp"
#include <iostream>
#include <set>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
template <class F> MedicalVolume volume(glm::ivec3 dims, F f) {
  MedicalVolume result;
  result.dimensions = dims;
  for (int z = 0; z < dims.z; ++z)
    for (int y = 0; y < dims.y; ++y)
      for (int x = 0; x < dims.x; ++x)
        result.density.push_back(f(glm::dvec3(x, y, z)));
  result.labels.assign(result.density.size(), 0);
  return result;
}
void indexing() {
  const glm::ivec3 dims(3, 4, 5);
  std::set<std::size_t> ids;
  for (int a = 0; a < 3; ++a) {
    auto extents = dims;
    --extents[a];
    for (int z = 0; z < extents.z; ++z)
      for (int y = 0; y < extents.y; ++y)
        for (int x = 0; x < extents.x; ++x)
          require(ids.insert(trilinearGridEdgeIndex(dims, a, {x, y, z})).second,
                  "Different native grid edges share an ID");
  }
  require(ids.size() == trilinearGridEdgeCount(dims) && *ids.begin() == 0 &&
              *ids.rbegin() + 1 == ids.size(), "Edge IDs are not dense");
}
void fixtures() {
  for (int axis = 0; axis < 3; ++axis) {
    const auto source = volume({3, 4, 5}, [=](glm::dvec3 p) { return p[axis] - 1; });
    const auto result = trilinearLevelComponents(TrilinearField(source), 0);
    require(result.count == 1 && result.visitedCells == 24,
            "Shared level faces/edges disconnected a plane");
  }
  auto source = volume({3, 3, 3}, [](glm::dvec3 p) {
    return (p.x - 1)*(p.y - 1)*(p.z - 1);
  });
  const auto before = source.density;
  const auto sheets = trilinearLevelComponents(TrilinearField(source), .25);
  require(sheets.count == 4, "Global product field should have four disjoint sheets");
  require(trilinearLevelComponents(TrilinearField(source), 0).count == 1,
          "Stationary planes should connect at their intersections");
  const auto band = trilinearBandComponents(TrilinearField(source),
      TrilinearRational(1, 8), TrilinearRational(3, 8));
  require(band.count == 4 && trilinearBandComponents(TrilinearField(source),
      TrilinearRational(-1, 8), TrilinearRational(1, 8)).count == 1,
      "Global rational bands lost component incidence");
  const auto point = trilinearBandConnectivity(TrilinearField(source).cell({1, 1, 1}),
      TrilinearRational(1, 8), TrilinearRational(3, 8), 2, glm::dvec3(.75, .75, .5));
  require(point.pointEdge >= 0, "Interior band point has no edge anchor");
  source.labels.assign(source.labels.size(), 6);
  require(trilinearLevelComponents(TrilinearField(source), .25).component == sheets.component &&
              source.density == before, "Labels changed topology or native samples were modified");
  const auto peaks = volume({5, 3, 3}, [](glm::dvec3 p) {
    return p.y == 1 && p.z == 1 && (p.x == 1 || p.x == 3) ? 1 : 0;
  });
  for (double level : {.5, 1.})
    require(trilinearLevelComponents(TrilinearField(peaks), level).count == 2,
            "Separate bubbles/native maxima were merged");
  const auto plateau = volume({3, 4, 5}, [](glm::dvec3) { return 7; });
  const auto filled = trilinearLevelComponents(TrilinearField(plateau), 7);
  require(filled.count == 1 && filled.exactCells == 0,
          "Constant CT should be one connected level region");
  require(trilinearLevelComponents(TrilinearField(plateau), 6).count == 0,
          "An empty global level should have no components");
  bool refused = false;
  try { trilinearLevelComponents(TrilinearField(plateau), 7, 1); }
  catch (const std::length_error &) { refused = true; }
  require(refused, "Memory budget was ignored");
  refused = false;
  try { trilinearGridEdgeIndex({3, 4, 5}, 0, {2, 0, 0}); }
  catch (const std::out_of_range &) { refused = true; }
  require(refused, "Out-of-grid edge accepted");
}
} // namespace
int main() {
  try {
    indexing();
    fixtures();
    std::cout << "PASS exact global level components and native grid-edge correspondence\n";
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
}
