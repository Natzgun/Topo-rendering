// The fast global order (counting sort of native HU, filtered event sort and
// merge) must equal the exact comparison sort, ties broken by graph ID.
#include "../src/medical/TrilinearGraphOrder.hpp"
#include "../src/medical/TrilinearImplicitGraph.hpp"
#include <algorithm>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>

using namespace topology;
using Id = detail::TrilinearImplicitGraph::Id;
namespace {
void require(bool condition, const std::string &message) {
  if (!condition) throw std::runtime_error(message);
}
std::vector<Id> exactOrder(const detail::TrilinearImplicitGraph &graph) {
  std::vector<Id> order(graph.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](Id a, Id b) {
    const int sign = graph.compare(a, b);
    return sign ? sign < 0 : a < b;
  });
  return order;
}
void check(const MedicalVolume &source, const std::string &name) {
  const auto graph = detail::trilinearImplicitGraph(source);
  const auto fast = detail::trilinearGraphOrder(graph, {});
  require(fast.order == exactOrder(graph), name + ": fast order differs from the exact sort");
  require(fast.rank.size() == graph.size(), name + ": missing ranks");
  for (Id a = 0; a < graph.size(); ++a)
    for (Id b = 0; b < graph.size(); ++b) {
      const int byRank = fast.rank[a] < fast.rank[b] ? -1 : fast.rank[a] > fast.rank[b] ? 1 : 0;
      require(byRank == graph.compare(a, b), name + ": rank order differs from exact comparison");
    }
}
MedicalVolume random(glm::ivec3 dimensions, unsigned seed, float (*value)(unsigned)) {
  MedicalVolume source;
  source.dimensions = dimensions;
  unsigned state = seed;
  for (int i = 0; i < dimensions.x*dimensions.y*dimensions.z; ++i) {
    state = state*1664525u + 1013904223u;
    source.density.push_back(value(state >> 8));
  }
  return source;
}
} // namespace
int main() {
  try {
    for (unsigned seed = 1; seed < 7; ++seed) {
      // Integral HU with many ties: counting path, face and body events.
      check(random({6, 5, 4}, seed, [](unsigned s) { return float(int(s % 7) - 3); }), "integral");
      // Nonintegral binary fractions: comparison path and rational events.
      check(random({5, 4, 4}, seed, [](unsigned s) { return float(int(s % 33) - 16)/8.f; }), "fractional");
      // Range wider than the counting table: exact float sort with ID ties.
      check(random({4, 4, 3}, seed, [](unsigned s) { return float(int(s % 5) - 2)*4194304.f; }), "wide");
      // Values that are not short binary fractions (denoised-like fields).
      check(random({5, 4, 3}, seed, [](unsigned s) { return float(s % 1000)*.0137f - 6.f; }), "denoised");
    }
    MedicalVolume zeros;
    zeros.dimensions = {3, 2, 2};
    zeros.density = {0.f, -0.f, 1.f, -0.f, 0.f, -1.f, 1.f, 0.f, -0.f, 1.f, 0.f, -0.f};
    check(zeros, "signed zeros");
    MedicalVolume constant;
    constant.dimensions = {3, 3, 3};
    constant.density.assign(27, -1024);
    check(constant, "constant");
    // Interior body saddles at irrational heights next to native values.
    MedicalVolume body;
    body.dimensions = {2, 2, 2};
    for (int z = 0; z < 2; ++z) for (int y = 0; y < 2; ++y) for (int x = 0; x < 2; ++x) {
      const glm::dvec3 p = glm::dvec3(x, y, z) - .5;
      body.density.push_back(float(p.x*p.y*p.z - (p.x + p.y + p.z)/8));
    }
    check(body, "body saddles");
    std::cout << "PASS fast trilinear graph order equals the exact sort\n";
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
}
