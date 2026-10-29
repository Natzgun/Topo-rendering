#include "../src/medical/TrilinearCellKernel.hpp"
#include "../src/medical/TrilinearExact.hpp"
#include "topology/medical/TrilinearLevelComponents.hpp"
#include <algorithm>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <tuple>

using namespace topology;
using namespace topology::detail;
namespace {
void require(bool condition, const char *message) {
  if (!condition) throw std::runtime_error(message);
}
// A deliberately small, explicit test assembly, not the production CT layout.
// Each interface has native-corner portals and one canonical strict face saddle.
struct Assembly {
  std::vector<ExactRoot> values;
  std::vector<std::array<unsigned, 2>> edges;
  explicit Assembly(const MedicalVolume &source) {
    const TrilinearField field(source);
    const auto dims = source.dimensions;
    for (float value : source.density) values.push_back({binary(value), 0, 0});
    std::map<std::tuple<int, int, int, int>, unsigned> faces;
    for (int z = 0; z < dims.z - 1; ++z)
      for (int y = 0; y < dims.y - 1; ++y)
        for (int x = 0; x < dims.x - 1; ++x) {
          const glm::ivec3 low(x, y, z);
          std::array<float, 8> corners;
          std::array<unsigned, 8> native;
          for (unsigned i = 0; i < 8; ++i) {
            native[i] = field.vertexIndex(low + glm::ivec3(i & 1, (i >> 1) & 1, (i >> 2) & 1));
            corners[i] = source.density[native[i]];
          }
          const auto kernel = trilinearCellKernel(corners);
          std::vector<int> ids(kernel.values.size(), -1);
          const auto portal = [&](unsigned local, unsigned global) {
            require(compare(kernel.values[local], values[global]) == 0, "Portal scalar changed at interface");
            if (ids[local] < 0) ids[local] = global;
            else if (unsigned(ids[local]) != global) edges.push_back({unsigned(ids[local]), global});
          };
          for (unsigned i = 0; i < 8; ++i) portal(kernel.corners[i], native[i]);
          for (int face = 0; face < 6; ++face) if (kernel.faces[face] >= 0) {
            auto p = low;
            p[face / 2] += face % 2;
            const auto key = std::make_tuple(face / 2, p.x, p.y, p.z);
            const auto inserted = faces.emplace(key, values.size());
            if (inserted.second) values.push_back(kernel.values[kernel.faces[face]]);
            portal(kernel.faces[face], inserted.first->second);
          }
          for (unsigned i = 0; i < ids.size(); ++i) if (ids[i] < 0) {
            ids[i] = values.size();
            values.push_back(kernel.values[i]);
          }
          for (const auto &edge : kernel.edges)
            edges.push_back({unsigned(ids[edge[0]]), unsigned(ids[edge[1]])});
        }
  }
};
void check(const MedicalVolume &source) {
  const Assembly assembly(source);
  std::vector<ExactRoot> heights = assembly.values;
  std::sort(heights.begin(), heights.end(), [](const auto &a, const auto &b) { return compare(a, b) < 0; });
  heights.erase(std::unique(heights.begin(), heights.end(), [](const auto &a, const auto &b) {
    return compare(a, b) == 0;
  }), heights.end());
  std::vector<Rational> levels;
  for (const auto &height : heights) if (height.b == 0) levels.push_back(height.a);
  for (unsigned i = 1; i < heights.size(); ++i)
    levels.push_back(trilinearBetweenValues(heights[i - 1], heights[i]));
  const auto bounds = std::minmax_element(source.density.begin(), source.density.end());
  const TrilinearField field(source);
  for (const auto &level : levels) for (bool upper : {false, true}) {
    std::vector<unsigned> parent(assembly.values.size());
    std::iota(parent.begin(), parent.end(), 0);
    const auto root = [&](unsigned id) {
      while (parent[id] != id) { parent[id] = parent[parent[id]]; id = parent[id]; }
      return id;
    };
    const auto active = [&](unsigned id) {
      const int sign = compare(assembly.values[id], {level, 0, 0});
      return upper ? sign >= 0 : sign <= 0;
    };
    for (const auto &edge : assembly.edges)
      if (active(edge[0]) && active(edge[1])) parent[root(edge[0])] = root(edge[1]);
    const auto exact = trilinearBandComponents(field, upper ? level : binary(*bounds.first),
                                               upper ? binary(*bounds.second) : level);
    // A native x-edge is a complete anchor for each active native vertex.
    // Check a bijection of components, not just agreement of component counts.
    std::map<unsigned, std::size_t> forward;
    std::map<std::size_t, unsigned> backward;
    const auto dims = source.dimensions;
    for (unsigned i = 0; i < source.density.size(); ++i) if (active(i)) {
      glm::ivec3 p(i % dims.x, (i / dims.x) % dims.y, i / (std::size_t(dims.x)*dims.y));
      if (p.x == dims.x - 1) --p.x;
      const auto component = exact.component[trilinearGridEdgeIndex(dims, 0, p)];
      require(component != TrilinearGridComponents::absent, "Active native portal has no exact anchor");
      const auto a = forward.emplace(root(i), component);
      const auto b = backward.emplace(component, root(i));
      require((a.second || a.first->second == component) && (b.second || b.first->second == root(i)),
              "Glued kernels disagree with global exact filtration connectivity");
    }
    require(forward.size() == exact.count, "Glued kernel lost an unanchored continuous component");
  }
}
} // namespace
int main() {
  try {
    // All axes, both face orientations, ties and interior stationary continua.
    for (int axis = 0; axis < 3; ++axis) for (unsigned seed = 0; seed < 24; ++seed) {
      MedicalVolume source;
      source.dimensions = {2, 2, 2};
      source.dimensions[axis] = 3;
      unsigned state = 991u + seed*811u;
      for (int i = 0; i < 12; ++i) {
        state = state*1664525u + 1013904223u;
        source.density.push_back(int((state >> 16) % 5) - 2);
      }
      check(source);
    }
    for (unsigned seed = 0; seed < 8; ++seed) {
      MedicalVolume source;
      source.dimensions = {3, 3, 3};
      unsigned state = 3581u + seed*263u;
      for (int i = 0; i < 27; ++i) {
        state = state*1664525u + 1013904223u;
        source.density.push_back(int((state >> 16) % 5) - 2);
      }
      check(source);
    }
    MedicalVolume plateau;
    plateau.dimensions = {3, 3, 3};
    plateau.density.assign(27, 7);
    check(plateau);
    std::cout << "PASS shared-face kernel gluing against exact global sublevel/superlevel components\n";
  } catch (const std::exception &error) { std::cerr << "FAIL: " << error.what() << '\n'; return 1; }
}
