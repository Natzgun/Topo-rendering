#include "topology/medical/TrilinearLevelSet.hpp"
#include "TrilinearProjection.hpp"
#include <numeric>

namespace topology {
TrilinearLevelConnectivity trilinearLevelConnectivity(const TrilinearCell &cell,
    double level, int projectionAxis) {
  using namespace detail;
  const TrilinearProjection p(cell, level, false, projectionAxis);
  // The projection of f=t is {A<=0,B>=0} union {A>=0,B<=0}.
  // Each oriented piece has a closed interval fiber, possibly a singleton.
  std::vector<unsigned> parent(2*p.sections.size());
  std::iota(parent.begin(), parent.end(), 0);
  const auto root = [&](unsigned i) {
    while (parent[i] != i) {
      parent[i] = parent[parent[i]];
      i = parent[i];
    }
    return i;
  };
  const auto join = [&](unsigned a, unsigned b) { parent[root(a)] = root(b); };
  std::vector<bool> active(parent.size());
  for (unsigned i = 0; i < p.sections.size(); ++i) {
    int s[2][2];
    for (int side = 0; side < 2; ++side)
      for (int row = 0; row < 2; ++row)
        s[side][row] = polynomialSign(p.f[side][row], p.sections[i]);
    const int determinant = polynomialSign(p.resultant, p.sections[i]);
    for (unsigned orientation = 0; orientation < 2; ++orientation) {
      const int sign = orientation == 0 ? 1 : -1;
      active[2*i + orientation] = intervalsOverlap(
          sign*s[0][0], sign*s[0][1], -sign*s[1][0], -sign*s[1][1], -determinant);
      if (i && active[2*i + orientation] && active[2*(i - 1) + orientation])
        join(2*i + orientation, 2*(i - 1) + orientation);
    }
    // The pieces meet exactly where A=B=0 has a solution in [0,1].
    if (determinant == 0 && s[0][0]*s[0][1] <= 0 && s[1][0]*s[1][1] <= 0)
      join(2*i, 2*i + 1);
  }
  TrilinearLevelConnectivity result;
  result.component.fill(-1);
  std::array<unsigned, 12> edgeRoots{};
  for (unsigned edge = 0; edge < 12; ++edge) {
    const unsigned a = edge / 4, b = (a + 1) % 3, c = (a + 2) % 3;
    const unsigned low = (((edge % 4) & 1) << b) | (((edge % 4) >> 1) << c);
    const unsigned high = low | (1 << a);
    if (detail::sign(p.values[low])*detail::sign(p.values[high]) > 0)
      continue;
    // Choose an exact point on the intersected edge. For an entire level edge,
    // its low endpoint represents that connected anchor without perturbation.
    const Rational t = p.values[low] == p.values[high] ? Rational(0)
        : Rational(-p.values[low] / (p.values[high] - p.values[low]));
    std::array<Rational, 3> q{Rational(low & 1), Rational((low >> 1) & 1),
                              Rational((low >> 2) & 1)};
    q[a] = t;
    unsigned section = 0;
    while (section < p.sections.size() &&
           compare(p.sections[section], {q[p.x], 0, 0}) != 0)
      section += 2;
    if (section >= p.sections.size())
      throw std::logic_error("Level edge anchor has no exact projection section");
    std::array<Rational, 2> sheet;
    for (int side = 0; side < 2; ++side) {
      const auto &endpoints = p.f[side];
      const Rational bottom = endpoints[0][0] + endpoints[0][1]*q[p.x];
      const Rational top = endpoints[1][0] + endpoints[1][1]*q[p.x];
      sheet[side] = (1 - q[p.y])*bottom + q[p.y]*top;
    }
    const unsigned orientation = sheet[0] <= 0 && sheet[1] >= 0 ? 0 : 1;
    if (!active[2*section + orientation])
      throw std::logic_error("Level edge anchor has no feasible oriented fiber");
    edgeRoots[edge] = root(2*section + orientation);
    int label = edge;
    for (unsigned previous = 0; previous < edge; ++previous)
      if (result.component[previous] >= 0 && edgeRoots[previous] == edgeRoots[edge]) {
        label = result.component[previous];
        break;
      }
    result.component[edge] = label;
    result.count += label == static_cast<int>(edge);
  }
  // Every projected component must have an edge anchor; do not silently discard
  // an unrepresented component if the decomposition is ever changed incorrectly.
  for (unsigned i = 0; i < active.size(); ++i)
    if (active[i]) {
      bool found = false;
      for (unsigned edge = 0; edge < 12; ++edge)
        found |= result.component[edge] >= 0 && edgeRoots[edge] == root(i);
      if (!found)
        throw std::logic_error("Exact level component has no cube edge anchor");
    }
  return result;
}
} // namespace topology
