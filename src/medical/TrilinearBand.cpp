#include "topology/medical/TrilinearBand.hpp"
#include "TrilinearProjection.hpp"
#include <numeric>

namespace topology {
TrilinearRational trilinearBetweenValues(const TrilinearCriticalValue &left,
                                        const TrilinearCriticalValue &right) {
  using namespace detail;
  if (compareTrilinearCriticalValues(left, right) >= 0)
    throw std::invalid_argument("Separating critical values must be strictly ordered");
  // sqrt(d)<=d+1 supplies finite rational bounds at any scalar scale.
  Rational low = left.a - abs(left.b)*(left.d + 1);
  Rational high = right.a + abs(right.b)*(right.d + 1);
  for (;;) {
    const Rational middle = (low + high)/2;
    if (compare({middle, 0, 0}, left) <= 0)
      low = middle;
    else if (compare({middle, 0, 0}, right) >= 0)
      high = middle;
    else
      return middle;
  }
}
TrilinearBandConnectivity trilinearBandConnectivity(const TrilinearCell &cell,
    const TrilinearRational &low, const TrilinearRational &high,
    int projectionAxis, std::optional<glm::dvec3> queryPoint) {
  using namespace detail;
  if (low > high || projectionAxis < 0 || projectionAxis > 2)
    throw std::invalid_argument("Expected ordered band bounds and projection axis 0..2");
  const int z = projectionAxis, x = (z + 1) % 3, y = (z + 2) % 3;
  std::array<Rational, 8> values;
  for (int i = 0; i < 8; ++i)
    values[i] = binary(cell.value({i & 1, (i >> 1) & 1, (i >> 2) & 1}));
  // Project to P={A<=high,B>=low} union Q={B<=high,A>=low}.
  // At fixed x each piece is an intersection of two intervals in y.
  std::array<std::array<Polynomial, 2>, 4> f;
  for (int row = 0; row < 2; ++row) {
    const Rational a = values[row << y], b = values[(row << y) | (1 << z)];
    const Rational da = values[(row << y) | (1 << x)] - a;
    const Rational db = values[(row << y) | (1 << z) | (1 << x)] - b;
    f[0][row] = {Rational(a - high), da, 0};
    f[1][row] = {Rational(low - b), -db, 0};
    f[2][row] = {Rational(b - high), db, 0};
    f[3][row] = {Rational(low - a), -da, 0};
  }
  std::array<std::array<Polynomial, 4>, 4> determinants{};
  std::vector<ExactRoot> events{{0, 0, 0}, {1, 0, 0}};
  const auto addRoots = [&](const Polynomial &p) {
    for (const auto &r : roots(p))
      if (compare(r, {0, 0, 0}) >= 0 && compare(r, {1, 0, 0}) <= 0)
        events.push_back(r);
  };
  for (const auto &constraint : f)
    for (const auto &endpoint : constraint)
      addRoots(endpoint);
  for (unsigned a = 0; a < 4; ++a)
    for (unsigned b = a + 1; b < 4; ++b) {
      auto &d = determinants[a][b];
      for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
          d[i + j] += f[a][0][i]*f[b][1][j] - f[b][0][i]*f[a][1][j];
      addRoots(d);
    }
  std::sort(events.begin(), events.end(), [](const auto &a, const auto &b) { return compare(a, b) < 0; });
  events.erase(std::unique(events.begin(), events.end(),
      [](const auto &a, const auto &b) { return compare(a, b) == 0; }), events.end());
  std::vector<ExactRoot> sections;
  for (std::size_t i = 0; i < events.size(); ++i) {
    if (i)
      sections.push_back({separator(events[i - 1], events[i]), 0, 0});
    sections.push_back(events[i]);
  }
  std::vector<unsigned> parent(2*sections.size());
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
  for (unsigned i = 0; i < sections.size(); ++i) {
    int signs[4][2];
    for (int a = 0; a < 4; ++a)
      for (int row = 0; row < 2; ++row)
        signs[a][row] = polynomialSign(f[a][row], sections[i]);
    const auto pair = [&](unsigned a, unsigned b) {
      return intervalsOverlap(signs[a][0], signs[a][1], signs[b][0], signs[b][1],
                               polynomialSign(determinants[a][b], sections[i]));
    };
    active[2*i] = pair(0, 1);
    active[2*i + 1] = pair(2, 3);
    for (unsigned side = 0; side < 2; ++side)
      if (i && active[2*i + side] && active[2*(i - 1) + side])
        join(2*i + side, 2*(i - 1) + side);
    bool common = active[2*i] && active[2*i + 1];
    for (unsigned a = 0; a < 4 && common; ++a)
      for (unsigned b = a + 1; b < 4; ++b)
        common &= pair(a, b); // Intervals have a common point iff pairwise intersecting.
    if (common)
      join(2*i, 2*i + 1);
  }
  const auto componentAt = [&](const std::array<Rational, 3> &q) {
    unsigned section = 0;
    while (section + 2 < sections.size() && compare(sections[section + 2], {q[x], 0, 0}) <= 0)
      section += 2;
    if (compare(sections[section], {q[x], 0, 0}) < 0)
      ++section;
    int side = -1;
    for (int orientation = 0; orientation < 2; ++orientation) {
      bool feasible = true;
      for (int a = 2*orientation; a < 2*orientation + 2; ++a) {
        const Rational bottom = f[a][0][0] + f[a][0][1]*q[x];
        const Rational top = f[a][1][0] + f[a][1][1]*q[x];
        feasible &= (1 - q[y])*bottom + q[y]*top <= 0;
      }
      if (feasible)
        side = orientation;
    }
    if (side < 0 || !active[2*section + side])
      throw std::logic_error("Band point has no feasible projection component");
    return root(2*section + side);
  };
  TrilinearBandConnectivity result;
  result.component.fill(-1);
  std::array<unsigned, 12> edgeRoots{};
  for (unsigned edge = 0; edge < 12; ++edge) {
    const unsigned a = edge / 4, b = (a + 1) % 3, c = (a + 2) % 3;
    const unsigned first = (((edge % 4) & 1) << b) | (((edge % 4) >> 1) << c);
    const Rational v0 = values[first], v1 = values[first | (1 << a)];
    if (std::min(v0, v1) > high || std::max(v0, v1) < low)
      continue;
    const Rational target = std::max(low, std::min(high, v0));
    std::array<Rational, 3> q{first & 1, (first >> 1) & 1, (first >> 2) & 1};
    q[a] = v0 == v1 ? Rational(0) : Rational((target - v0)/(v1 - v0));
    edgeRoots[edge] = componentAt(q);
    int label = edge;
    for (unsigned previous = 0; previous < edge; ++previous)
      if (result.component[previous] >= 0 && edgeRoots[previous] == edgeRoots[edge]) {
        label = result.component[previous];
        break;
      }
    result.component[edge] = label;
    result.count += label == static_cast<int>(edge);
  }
  for (unsigned i = 0; i < active.size(); ++i)
    if (active[i]) {
      bool anchored = false;
      for (unsigned edge = 0; edge < 12; ++edge)
        anchored |= result.component[edge] >= 0 && edgeRoots[edge] == root(i);
      if (!anchored)
        throw std::logic_error("Band component has no cube-edge anchor");
    }
  if (queryPoint) {
    std::array<Rational, 3> q;
    for (int a = 0; a < 3; ++a) {
      q[a] = binary((*queryPoint)[a]);
      if (q[a] < 0 || q[a] > 1)
        throw std::out_of_range("Band query point outside unit cell");
    }
    Rational value = 0;
    for (int i = 0; i < 8; ++i) {
      Rational weight = 1;
      for (int a = 0; a < 3; ++a)
        weight *= (i & (1 << a)) ? q[a] : Rational(1 - q[a]);
      value += values[i]*weight;
    }
    if (value >= low && value <= high) {
      const auto r = componentAt(q);
      for (unsigned edge = 0; edge < 12; ++edge)
        if (result.component[edge] >= 0 && edgeRoots[edge] == r) {
          result.pointEdge = result.component[edge];
          break;
        }
    }
  }
  return result;
}
} // namespace topology
