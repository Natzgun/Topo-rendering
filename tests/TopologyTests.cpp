#include "topology/topology/Graph.hpp"
#include "topology/topology/LevelSet.hpp"
#include "topology/topology/Mapper.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <queue>
#include <set>
#include <stdexcept>

using namespace topology;

namespace {
void require(bool condition, const std::string &message) {
  if (!condition)
    throw std::runtime_error(message);
}

void checkMesh(const SurfaceMesh &mesh, int expectedEuler) {
  std::map<std::pair<unsigned, unsigned>, int> incidence;
  for (const auto &t : mesh.triangles) {
    for (unsigned id : t)
      require(id < mesh.vertices.size(), "Triangle index out of bounds");
    const auto a = mesh.vertices[t[0]].position;
    const auto b = mesh.vertices[t[1]].position;
    const auto c = mesh.vertices[t[2]].position;
    require(glm::length(glm::cross(b - a, c - a)) > 1e-8f,
            "Degenerate triangle");
    for (int i = 0; i < 3; ++i) {
      const unsigned u = t[i], v = t[(i + 1) % 3];
      ++incidence[std::minmax(u, v)];
    }
  }
  for (const auto &entry : incidence)
    require(entry.second == 2, "Open seam or nonmanifold edge");
  const int euler = static_cast<int>(mesh.vertices.size()) -
                    static_cast<int>(incidence.size()) +
                    static_cast<int>(mesh.triangles.size());
  require(euler == expectedEuler, "Incorrect mesh Euler characteristic");
}

void checkMapper(const SurfaceMesh &mesh, const Graph &graph) {
  const auto neighbors = mesh.adjacency();
  std::vector<bool> covered(mesh.vertices.size(), false);
  std::set<std::pair<unsigned, unsigned>> edges;
  for (const auto &edge : graph.edges) {
    require(edge.from < graph.nodes.size() && edge.to < graph.nodes.size(),
            "Invalid Mapper endpoint");
    require(edge.from != edge.to, "Mapper self-edge");
    require(edges.emplace(std::minmax(edge.from, edge.to)).second,
            "Duplicate Mapper edge");
  }
  for (const auto &node : graph.nodes) {
    require(!node.members.empty(), "Empty Mapper cluster");
    std::set<unsigned> remaining(node.members.begin(), node.members.end());
    for (unsigned v : node.members) {
      require(v < mesh.vertices.size(), "Invalid Mapper member");
      const float h = mesh.vertices[v].position.y;
      require(h >= node.lower && h <= node.upper,
              "Vertex outside cover interval");
      covered[v] = true;
    }
    std::queue<unsigned> pending;
    pending.push(*remaining.begin());
    remaining.erase(remaining.begin());
    while (!pending.empty()) {
      const auto v = pending.front();
      pending.pop();
      for (unsigned next : neighbors[v])
        if (remaining.erase(next))
          pending.push(next);
    }
    require(remaining.empty(), "Mapper node is not connected");
  }
  require(std::all_of(covered.begin(), covered.end(),
                      [](bool value) { return value; }),
          "Cover misses vertices");
  for (unsigned i = 0; i < graph.nodes.size(); ++i) {
    const std::set<unsigned> members(graph.nodes[i].members.begin(),
                                     graph.nodes[i].members.end());
    for (unsigned j = i + 1; j < graph.nodes.size(); ++j) {
      bool shared = false;
      for (unsigned v : graph.nodes[j].members)
        shared |= members.count(v) != 0;
      require(shared == (edges.count({i, j}) != 0),
              "Mapper edge does not match shared membership");
    }
  }
}

void checkSlice(const SurfaceMesh &mesh, float height, unsigned expected) {
  const auto level = extractLevelSet(mesh, height);
  require(level.components == expected,
          "Wrong level-set count at height " + std::to_string(height) +
              ": expected " + std::to_string(expected) + ", got " +
              std::to_string(level.components));
  for (const auto &segment : level.segments) {
    require(std::abs(segment.a.y - height) < 1e-5f &&
                std::abs(segment.b.y - height) < 1e-5f,
            "Contour vertex not on cutting plane");
    require(segment.component < level.components,
            "Invalid contour component ID");
  }
}
} // namespace

int main() {
  try {
    for (Shape shape : {Shape::VerticalTorus, Shape::Sphere,
                        Shape::HorizontalTorus, Shape::BranchedTorus}) {
      const auto surface = makeSurface(shape);
      const auto mesh = surface->triangulate();
      checkMesh(mesh, shape == Shape::Sphere ? 2 : 0);
      const auto reeb = analyticReebGraph(shape);
      require(reeb.componentCount() == 1, "Reeb graph should be connected");
      require(reeb.cycleRank() == (shape == Shape::Sphere ? 0 : 1),
              "Wrong analytic Reeb cycle rank");
      const auto mapper = MapperBuilder{}.build(mesh, {});
      checkMapper(mesh, mapper);
      require(mapper.componentCount() == 1,
              "Default Mapper should be connected");
      require(mapper.cycleRank() == (shape == Shape::Sphere ? 0 : 1),
              "Wrong default Mapper cycle rank");
      checkSlice(mesh, mesh.minHeight - 0.1f, 0);
      checkSlice(mesh, mesh.maxHeight + 0.1f, 0);
      checkSlice(mesh, 0.123f, shape == Shape::Sphere ? 1 : 2);
      checkSlice(mesh, 0.0f, shape == Shape::Sphere ? 1 : 2);
      if (shape == Shape::VerticalTorus) {
        checkSlice(mesh, -1.23f, 1);
        checkSlice(mesh, 1.23f, 1);
        require(reeb.nodes.size() == 4 && reeb.edges.size() == 4,
                "Vertical torus needs two tails and parallel middle edges");
      }
      if (shape == Shape::HorizontalTorus)
        require(reeb.nodes.size() == 2 && reeb.edges.size() == 2,
                "Horizontal torus needs two parallel arcs");
      if (shape == Shape::BranchedTorus) {
        require(reeb.nodes.size() == 8 && reeb.edges.size() == 8,
                "Branched torus needs a cycle and three upper peaks");
        std::vector<unsigned> degree(reeb.nodes.size());
        for (const auto &edge : reeb.edges) {
          ++degree.at(edge.from);
          ++degree.at(edge.to);
          require(reeb.nodes[edge.from].position.y <
                      reeb.nodes[edge.to].position.y,
                  "Reeb edges must rise with height");
        }
        require(degree[1] == 3 && degree[2] == 3 && degree[3] == 3 &&
                    degree[4] == 3,
                "Expected two handle saddles and two upper branch saddles");
        require(degree[5] == 1 && degree[6] == 1 && degree[7] == 1,
                "Expected three distinct upper leaf peaks");
        checkSlice(mesh, 1.30f, 1);
        checkSlice(mesh, 1.65f, 2);
        checkSlice(mesh, 1.85f, 3);
        checkSlice(mesh, 2.00f, 2);
        checkSlice(mesh, 2.12f, 1);
        for (unsigned density : {64u, 192u}) {
          const auto sampled = surface->triangulate(density);
          checkMesh(sampled, 0);
          checkSlice(sampled, 1.85f, 3);
        }
      }
      std::cout << "PASS " << surface->name()
                << ": closed mesh, Reeb, Mapper, slices\n";
    }
    const auto coarse = SphereSurface{}.triangulate(64);
    for (unsigned resolution : {64u, 128u, 192u}) {
      const auto twin = TwinPeaksSurface{}.triangulate(resolution);
      checkMesh(twin, 2);
      checkSlice(twin, 0, 1);
      checkSlice(twin, 1.7f, 2);
      checkSlice(twin, 1.9f, 2);
      const auto tree = analyticReebGraph(Shape::TwinPeaks);
      require(tree.cycleRank() == 0 && tree.componentCount() == 1 &&
                  tree.edges.size() == 3,
              "Twin peaks must have a branched, acyclic contour reference");
      require(MapperBuilder{}.build(twin, {}).cycleRank() == 0,
              "Twin peaks Mapper gained a cycle");
    }
    std::cout << "PASS genus-zero twin peaks and contour reference\n";
    const auto fragmented = MapperBuilder{}.build(coarse, {32, 0.10f});
    checkMapper(coarse, fragmented);
    require(fragmented.componentCount() > 1,
            "Sparse overlap must not invent connectivity");
    bool rejected = false;
    try {
      MapperBuilder{}.build(coarse, {1, 0.35f});
    } catch (const std::invalid_argument &) {
      rejected = true;
    }
    require(rejected, "Invalid Mapper parameters were accepted");
    std::cout << "PASS sparse-sampling behavior and input validation\n";
    return 0;
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
}
