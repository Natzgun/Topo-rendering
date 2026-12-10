// Characterization: the persistence hierarchy of a production tree must equal
// ContourBranches built with the exact node comparator and the exact distance
// (exact difference rounded once to long double), whatever caches and ranks
// the exploration uses internally.
#include "topology/medical/TrilinearExploration.hpp"
#include "../src/medical/TrilinearExact.hpp"
#include <iostream>
#include <stdexcept>
#include <string>

using namespace topology;
namespace {
void require(bool condition, const std::string &message) {
  if (!condition) throw std::runtime_error(message);
}
// Independent copy of the reporting metric: exact for rational heights, and
// bisection of the exact difference to long-double precision for radicals.
long double exactDistance(TrilinearCriticalValue a, TrilinearCriticalValue b) {
  using namespace detail;
  const int order = compare(a, b);
  if (order == 0) return 0;
  if (order < 0) std::swap(a, b);
  if ((a.b == 0 || a.d == 0) && (b.b == 0 || b.d == 0))
    return Rational(a.a - b.a).convert_to<long double>();
  Rational low = 0, high = a.a + abs(a.b)*(a.d + 1) - b.a + abs(b.b)*(b.d + 1);
  for (;;) {
    const long double l = low.convert_to<long double>(), h = high.convert_to<long double>();
    if (std::isfinite(h) && h > 0 && h - l <= 8*std::numeric_limits<long double>::epsilon()*h)
      return l/2 + h/2;
    const Rational middle = (low + high)/2;
    const int sign = compare(a, {Rational(b.a + middle), b.b, b.d});
    if (sign == 0) return middle.convert_to<long double>();
    if (sign > 0) low = middle; else high = middle;
  }
}
unsigned radicalNodes = 0;
void check(const MedicalVolume &source, const std::string &name) {
  const auto tree = trilinearProductionTree(source);
  for (const auto &node : tree.nodes) radicalNodes += node.value.b != 0 && node.value.d != 0;
  const TrilinearExploration exploration(tree, source, source.density.size());
  const ContourBranches reference(trilinearOrderingGraph(tree),
      [&](unsigned a, unsigned b) { return exactDistance(tree.nodes[a].value, tree.nodes[b].value); },
      [&](unsigned a, unsigned b) {
        return compareTrilinearCriticalValues(tree.nodes[a].value, tree.nodes[b].value) < 0;
      });
  const auto &h = exploration.hierarchy;
  require(h.branches.size() == reference.branches.size(), name + ": branch count differs");
  for (std::size_t i = 0; i < h.branches.size(); ++i) {
    const auto &x = h.branches[i], &y = reference.branches[i];
    require(x.parent == y.parent && x.depth == y.depth && x.extremum == y.extremum &&
                x.saddle == y.saddle && x.persistence == y.persistence && x.arcs == y.arcs &&
                x.pruningPriority == y.pruningPriority,
            name + ": branch " + std::to_string(i) + " differs");
    require(exploration.measures[i].persistenceHu ==
                exactDistance(tree.nodes[x.extremum].value, tree.nodes[x.saddle].value),
            name + ": persistence measure differs");
  }
  require(h.arcBranch == reference.arcBranch && h.nodeBranch == reference.nodeBranch,
          name + ": region ownership differs");
}
template <class F> MedicalVolume random(glm::ivec3 dimensions, unsigned seed, F value) {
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
    for (unsigned seed = 1; seed < 5; ++seed) {
      check(random({9, 8, 7}, seed, [](unsigned s) { return float(int(s % 41) - 20); }), "integral noise");
      check(random({8, 7, 6}, seed, [](unsigned s) { return float(int(s % 5)); }), "plateaus");
      check(random({8, 7, 6}, seed, [](unsigned s) { return float(s % 1000)*.0137f - 6.f; }), "denoised");
    }
    require(radicalNodes > 0, "The corpus has no irrational (body saddle) heights");
    std::cout << "PASS trilinear exploration hierarchy equals the exact reference ("
              << radicalNodes << " irrational heights)\n";
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
}
