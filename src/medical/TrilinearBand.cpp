#include "topology/medical/TrilinearBand.hpp"
#include "TrilinearFilter.hpp"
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
namespace {
using namespace detail;
// An event root or a slab sample of the projection, with its enclosure and the
// polynomials that are known to vanish there because they produced it.
struct Section {
  ExactRoot exact;
  Interval x;
  unsigned zeros = 0;
};
struct Filtered {
  Polynomial exact;
  std::array<Interval, 3> bounds;
};
// Filter = false evaluates every predicate with rationals: the reference.
template <bool Filter>
TrilinearBandConnectivity bandConnectivity(const TrilinearCell &cell,
    const TrilinearRational &low, const TrilinearRational &high,
    int projectionAxis, std::optional<glm::dvec3> queryPoint) {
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
  // Polynomials by index: the eight constraint endpoints, then the six determinants.
  std::array<Filtered, 14> polynomials;
  const auto enclosed = [](const ExactRoot &r) {
    Interval x;
    if constexpr (Filter) {
      x = enclose(r.a);
      if (r.b != 0 && r.d != 0) x = x + enclose(r.b)*squareRoot(enclose(r.d));
    }
    return x;
  };
  const auto order = [](const Section &l, const Section &r) {
    if constexpr (Filter) {
      if (l.x.high < r.x.low) return -1;
      if (r.x.high < l.x.low) return 1;
      // Only exact values have zero-width enclosures.
      if (l.x.low == r.x.high && l.x.high == r.x.low) return 0;
    }
    return compare(l.exact, r.exact);
  };
  const auto rational = [&](const Rational &value) {
    Section section;
    section.exact = {value, 0, 0};
    section.x = enclosed(section.exact);
    return section;
  };
  const Section zero = rational(0), one = rational(1);
  std::vector<Section> events{zero, one};
  events.reserve(32);
  const auto addPolynomial = [&](unsigned index, const Polynomial &p) {
    polynomials[index].exact = p;
    if constexpr (Filter) {
      auto &c = polynomials[index].bounds;
      for (int i = 0; i < 3; ++i) c[i] = enclose(p[i]);
      // A line that keeps one strict sign at both ends has no root in [0,1].
      if (c[2].exactZero()) {
        const auto first = c[0].sign(), last = (c[0] + c[1]).sign();
        if (first && last && *first && *first == *last) return;
      }
    }
    for (auto &r : roots(p)) {
      Section section;
      section.exact = std::move(r);
      section.x = enclosed(section.exact);
      section.zeros = 1u << index;
      if (order(section, zero) >= 0 && order(section, one) <= 0)
        events.push_back(std::move(section));
    }
  };
  for (unsigned a = 0; a < 4; ++a)
    for (unsigned row = 0; row < 2; ++row)
      addPolynomial(2*a + row, f[a][row]);
  std::array<std::array<unsigned, 4>, 4> determinantIndex{};
  unsigned next = 8;
  for (unsigned a = 0; a < 4; ++a)
    for (unsigned b = a + 1; b < 4; ++b) {
      auto &d = determinants[a][b];
      for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
          d[i + j] += f[a][0][i]*f[b][1][j] - f[b][0][i]*f[a][1][j];
      determinantIndex[a][b] = next;
      addPolynomial(next++, d);
    }
  std::sort(events.begin(), events.end(), [&](const auto &a, const auto &b) { return order(a, b) < 0; });
  std::vector<Section> sections;
  sections.reserve(2*events.size());
  for (auto &event : events) {
    if (!sections.empty() && order(sections.back(), event) == 0) {
      sections.back().zeros |= event.zeros;
      continue;
    }
    if (!sections.empty()) {
      const Section &previous = sections.back();
      Section slab;
      bool found = false;
      if constexpr (Filter)
        if (previous.x.high < event.x.low) {
          // Any rational strictly between two events samples the same slab.
          const double middle = previous.x.high/2 + event.x.low/2;
          if (middle > previous.x.high && middle < event.x.low) {
            slab.exact = {binary(middle), 0, 0};
            slab.x = {middle, middle};
            found = true;
          }
        }
      if (!found) slab = rational(separator(previous.exact, event.exact));
      sections.push_back(std::move(slab));
    }
    sections.push_back(std::move(event));
  }
  const auto signAt = [&](unsigned index, const Section &section) {
    if constexpr (Filter) {
      if (section.zeros & (1u << index)) return 0;
      const auto &c = polynomials[index].bounds;
      if (const auto known = (c[0] + section.x*(c[1] + section.x*c[2])).sign()) return *known;
    }
    return polynomialSign(polynomials[index].exact, section.exact);
  };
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
        signs[a][row] = signAt(2*a + row, sections[i]);
    const auto pair = [&](unsigned a, unsigned b) {
      return intervalsOverlap(signs[a][0], signs[a][1], signs[b][0], signs[b][1],
                               signAt(determinantIndex[a][b], sections[i]));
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
    const Section at = rational(q[x]);
    unsigned section = 0;
    while (section + 2 < sections.size() && order(sections[section + 2], at) <= 0)
      section += 2;
    if (order(sections[section], at) < 0)
      ++section;
    Interval across;
    if constexpr (Filter) across = enclose(q[y]);
    int side = -1;
    for (int orientation = 0; orientation < 2; ++orientation) {
      bool feasible = true;
      for (int a = 2*orientation; a < 2*orientation + 2; ++a) {
        if constexpr (Filter) {
          const auto &first = polynomials[2*a].bounds, &second = polynomials[2*a + 1].bounds;
          const Interval value = (Interval{1, 1} - across)*(first[0] + first[1]*at.x) +
                                 across*(second[0] + second[1]*at.x);
          if (value.high <= 0) continue;
          if (value.low > 0) {
            feasible = false;
            continue;
          }
        }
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
    std::array<Rational, 3> q{first & 1, (first >> 1) & 1, (first >> 2) & 1};
    // Only the two projected coordinates locate the component.
    if (int(a) != z) {
      const Rational target = std::max(low, std::min(high, v0));
      q[a] = v0 == v1 ? Rational(0) : Rational((target - v0)/(v1 - v0));
    }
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
} // namespace

TrilinearBandConnectivity trilinearBandConnectivity(const TrilinearCell &cell,
    const TrilinearRational &low, const TrilinearRational &high,
    int projectionAxis, std::optional<glm::dvec3> queryPoint) {
  return bandConnectivity<true>(cell, low, high, projectionAxis, queryPoint);
}
TrilinearBandConnectivity trilinearBandConnectivityExact(const TrilinearCell &cell,
    const TrilinearRational &low, const TrilinearRational &high,
    int projectionAxis, std::optional<glm::dvec3> queryPoint) {
  return bandConnectivity<false>(cell, low, high, projectionAxis, queryPoint);
}
} // namespace topology
