#include "TrilinearCellKernel.hpp"
#include "TrilinearExact.hpp"
#include "topology/medical/TrilinearContourTree.hpp"
#include <algorithm>
#include <numeric>

namespace topology::detail {
namespace {
using Fixed = boost::multiprecision::int128_t;
bool fractionInside(std::int64_t n, std::int64_t d) {
  if (d < 0) { n = -n; d = -d; }
  return n > 0 && n < d;
}
int radical(Fixed a, Fixed b, const Fixed &n, const Fixed &d) {
  const auto s = [](const Fixed &v) { return v > 0 ? 1 : v < 0 ? -1 : 0; };
  if (a == 0) return s(b);
  if (b == 0 || s(a) == s(b)) return s(a);
  const int magnitude = s(Fixed(a*a*d - b*b*n));
  return magnitude == 0 ? 0 : magnitude > 0 ? s(a) : s(b);
}
} // namespace
std::optional<ExactRoot> trilinearCellFaceValue(const std::array<float, 8> &values, int face) {
  if (face < 0 || face >= 6)
    throw std::out_of_range("Expected cell face 0..5");
  const int axis = face / 2, side = face % 2, u = (axis + 1) % 3, v = (axis + 2) % 3;
  const unsigned first = side << axis;
  // Strict saddle coordinates require opposite signs on both pairs of edge
  // differences. Comparisons of native values are exact and need no rational
  // allocation. This also rejects affine and constant faces.
  const auto a0 = values[first], a1 = values[first | (1 << u)];
  const auto b0 = values[first | (1 << v)], b1 = values[first | (1 << u) | (1 << v)];
  if (!((a0 < a1 && b0 > b1) || (a0 > a1 && b0 < b1)) ||
      !((a0 < b0 && a1 > b1) || (a0 > b0 && a1 < b1))) return std::nullopt;
  const Rational a = binary(values[first]);
  const Rational b = binary(values[first | (1 << u)]) - a;
  const Rational c = binary(values[first | (1 << v)]) - a;
  const Rational d = binary(values[first | (1 << u) | (1 << v)]) - a - b - c;
  if (d == 0) return std::nullopt;
  const Rational x = -c/d, y = -b/d;
  if (x <= 0 || x >= 1 || y <= 0 || y >= 1) return std::nullopt;
  return ExactRoot{Rational(a - b*c/d), 0, 0};
}
bool trilinearCellNeedsInterior(const std::array<float, 8> &values) {
  if (std::any_of(values.begin(), values.end(), [](float v) { return !std::isfinite(v); }))
    throw std::invalid_argument("Cell kernels require finite native scalar values");
  if (std::all_of(values.begin(), values.end(), [&](float v) { return v == values[0]; })) return false;
  for (int a = 0; a < 3; ++a) {
    bool positive = true, negative = true, strict = false;
    for (int i = 0; i < 8; ++i) if (!(i & (1 << a))) {
      positive &= values[i | (1 << a)] >= values[i];
      negative &= values[i | (1 << a)] <= values[i];
      strict |= values[i | (1 << a)] != values[i];
    }
    if (strict && (positive || negative)) return false;
  }
  std::array<std::int64_t, 8> c;
  bool integer = true;
  for (int i = 0; i < 8; ++i) {
    integer &= std::isfinite(values[i]) && std::abs(values[i]) <= 65535 && std::trunc(values[i]) == values[i];
    c[i] = integer ? std::int64_t(values[i]) : 0;
  }
  const auto fallback = [&] {
    std::array<double, 8> v; std::copy(values.begin(), values.end(), v.begin());
    return !trilinearBodyStationaryValues(TrilinearCell(v)).empty();
  };
  if (!integer) return fallback();
  for (int a = 0; a < 3; ++a) for (int i = 0; i < 8; ++i)
    if (i & (1 << a)) c[i] -= c[i ^ (1 << a)];
  const auto b = c[1], cc = c[2], d = c[4], e = c[3], g = c[5], h = c[6], k = c[7];
  if (k == 0) {
    if (e == 0 || g == 0 || h == 0) return fallback();
    return fractionInside(h*b - g*cc - e*d, 2*e*g) &&
           fractionInside(-h*b + g*cc - e*d, 2*e*h) &&
           fractionInside(-h*b - g*cc + e*d, 2*g*h);
  }
  const std::array<std::int64_t, 3> linear{b*k - e*g, cc*k - e*h, d*k - g*h};
  const std::array<std::int64_t, 3> shift{h, g, e};
  int nonzero = 0, axis = -1, inside = 0;
  for (int i = 0; i < 3; ++i) {
    if (linear[i]) { ++nonzero; axis = i; }
    inside += fractionInside(-shift[i], k);
  }
  if (nonzero == 0) return inside >= 2;
  if (nonzero == 2) return false;
  if (nonzero == 1) {
    if (!fractionInside(-shift[axis], k)) return false;
    const auto u = shift[(axis + 1) % 3], v = shift[(axis + 2) % 3];
    const std::array<std::int64_t, 4> products{u*v, (u + k)*v, u*(v + k), (u + k)*(v + k)};
    const auto bounds = std::minmax_element(products.begin(), products.end());
    return -linear[axis] > *bounds.first && -linear[axis] < *bounds.second;
  }
  // |v|<2^16 gives |linear|<2^37 and |shift+k|<2^20.
  // The radical sign products are then <2^115, within signed int128.
  Fixed n = -Fixed(linear[1])*linear[2], denominator = linear[0];
  if (denominator < 0) { n = -n; denominator = -denominator; }
  if (n <= 0) return false;
  const int ks = k > 0 ? 1 : -1;
  for (int s : {-1, 1})
    if (ks*radical(-h, s, n, denominator) > 0 && ks*radical(-(h + k), s, n, denominator) < 0 &&
        ks*radical(-s*linear[2], -g, n, denominator) > 0 &&
        ks*radical(-s*linear[2], -(g + k), n, denominator) < 0 &&
        ks*radical(-s*linear[1], -e, n, denominator) > 0 &&
        ks*radical(-s*linear[1], -(e + k), n, denominator) < 0) return true;
  return false;
}
namespace {
struct LocalQuotient {
  TrilinearContourComplex complex;
  std::array<int, 6> faces;
};
LocalQuotient localQuotient(const std::array<float, 8> &values) {
  LocalQuotient result;
  result.faces.fill(-1);
  auto &complex = result.complex;
  complex.dimensions = {2, 2, 2};
  complex.vertexNodes.resize(8);
  std::array<double, 8> doubles;
  std::copy(values.begin(), values.end(), doubles.begin());
  const TrilinearCell cell(doubles);
  std::array<std::optional<ExactRoot>, 6> faces;
  for (float value : values) complex.heights.push_back({binary(value), 0, 0});
  for (int face = 0; face < 6; ++face) {
    faces[face] = trilinearCellFaceValue(values, face);
    if (faces[face]) complex.heights.push_back(*faces[face]);
  }
  for (const auto &event : trilinearBodyStationaryValues(cell))
    complex.heights.push_back(event.value);
  auto &heights = complex.heights;
  std::sort(heights.begin(), heights.end(), [](const auto &a, const auto &b) { return compare(a, b) < 0; });
  heights.erase(std::unique(heights.begin(), heights.end(),
      [](const auto &a, const auto &b) { return compare(a, b) == 0; }), heights.end());
  complex.cuts.push_back(heights.front().a);
  for (unsigned i = 1; i < heights.size(); ++i)
    complex.cuts.push_back(trilinearBetweenValues(heights[i - 1], heights[i]));
  complex.cuts.push_back(heights.back().a);
  std::array<unsigned, 12> previous{};
  for (unsigned batch = 0; batch < heights.size(); ++batch) {
    const auto band = trilinearBandConnectivity(cell, complex.cuts[batch], complex.cuts[batch + 1]);
    std::array<unsigned, 12> nodes{};
    for (unsigned edge = 0; edge < 12; ++edge) if (band.component[edge] == int(edge)) {
      nodes[edge] = complex.nodes.size();
      complex.nodes.push_back({heights[batch], batch, edge});
    }
    for (unsigned corner = 0; corner < 8; ++corner)
      if (compare(heights[batch], {binary(values[corner]), 0, 0}) == 0)
        complex.vertexNodes[corner] = nodes.at(band.component[corner >> 1]);
    for (int face = 0; face < 6; ++face) if (faces[face] && compare(heights[batch], *faces[face]) == 0) {
      const int axis = face / 2, along = (axis + 1) % 3;
      // First edge along the face's u direction, in local 12-edge ordering.
      const unsigned corner = (face % 2) << axis;
      const unsigned edge = 4*along + ((corner >> ((along + 1) % 3)) & 1) +
          2*((corner >> ((along + 2) % 3)) & 1);
      result.faces[face] = nodes.at(band.component[edge]);
    }
    if (batch) {
      std::vector<std::array<unsigned, 2>> incidence;
      for (unsigned edge = 0; edge < 12; ++edge) {
        const unsigned axis = edge / 4, u = (axis + 1) % 3, v = (axis + 2) % 3;
        const unsigned corner = ((edge % 4) & 1) << u | ((edge % 4) >> 1) << v;
        const auto a = binary(values[corner]), b = binary(values[corner | (1 << axis)]);
        if (complex.cuts[batch] < std::min(a, b) || complex.cuts[batch] > std::max(a, b)) continue;
        incidence.push_back({previous[edge], nodes.at(band.component[edge])});
      }
      std::sort(incidence.begin(), incidence.end());
      incidence.erase(std::unique(incidence.begin(), incidence.end()), incidence.end());
      // Every level component has a cube-edge anchor. Two distinct components
      // cannot share a band pair: that would be parallel edges in the Reeb graph
      // of a contractible cube. Thus edge anchors suffice without a second exact
      // level decomposition between every adjacent pair of bands.
      for (const auto &pair : incidence) complex.arcs.push_back({pair[0], pair[1], batch, 0});
    }
    for (unsigned edge = 0; edge < 12; ++edge) if (band.component[edge] >= 0)
      previous[edge] = nodes[band.component[edge]];
  }
  if (complex.nodes.empty() || complex.arcs.size() + 1 != complex.nodes.size())
    throw std::logic_error("Direct local quotient is not a tree");
  return result;
}
TrilinearCellKernel compileKernel(const std::array<float, 8> &values, bool reference) {
  TrilinearCellKernel result; result.faces.fill(-1);
  if (!trilinearCellNeedsInterior(values)) {
    for (unsigned i = 0; i < 8; ++i) {
      result.corners[i] = i; result.values.push_back({binary(values[i]), 0, 0});
      for (int a = 0; a < 3; ++a) if (!(i & (1 << a))) result.edges.push_back({i, i | (1u << a)});
    }
    for (int face = 0; face < 6; ++face) if (const auto value = trilinearCellFaceValue(values, face)) {
      const unsigned id = result.values.size(); result.faces[face] = id; result.values.push_back(*value);
      for (unsigned i = 0; i < 8; ++i) if (int((i >> (face / 2)) & 1) == face % 2)
        result.edges.push_back({id, i});
    }
    return result;
  }
  MedicalVolume local; local.dimensions = {2, 2, 2}; local.density.assign(values.begin(), values.end());
  const TrilinearField field(local);
  auto direct = reference ? LocalQuotient{} : localQuotient(values);
  const auto complex = reference ? trilinearContourComplex(field) : std::move(direct.complex);
  std::vector<std::vector<unsigned>> adjacent(complex.nodes.size());
  for (const auto &arc : complex.arcs) {
    adjacent[arc.from].push_back(arc.to); adjacent[arc.to].push_back(arc.from);
  }
  std::vector<bool> portal(complex.nodes.size());
  for (unsigned node : complex.vertexNodes) portal[node] = true;
  std::array<int, 6> faceNodes = direct.faces;
  if (reference) faceNodes.fill(-1);
  for (int face = 0; reference && face < 6; ++face) if (const auto value = trilinearCellFaceValue(values, face)) {
    const auto it = std::find_if(complex.heights.begin(), complex.heights.end(), [&](const auto &h) { return compare(h, *value) == 0; });
    const auto batch = std::size_t(it - complex.heights.begin());
    const auto band = trilinearBandComponents(field, complex.cuts[batch], complex.cuts[batch + 1]);
    const int a = face / 2, b = (a + 1) % 3;
    glm::ivec3 low(0); low[a] = face % 2;
    const auto anchor = band.component[trilinearGridEdgeIndex({2, 2, 2}, b, low)];
    for (unsigned node = 0; node < complex.nodes.size(); ++node)
      if (complex.nodes[node].batch == batch && complex.nodes[node].anchor == anchor) {
        faceNodes[face] = node; portal[node] = true; break;
      }
    if (faceNodes[face] < 0) throw std::logic_error("Shared-face portal lost in local quotient");
  }
  for (int node : faceNodes) if (node >= 0) portal[node] = true;
  std::vector<int> ids(complex.nodes.size(), -1);
  for (unsigned u = 0; u < ids.size(); ++u) {
    bool regular = adjacent[u].size() == 2;
    if (regular) {
      const auto a = complex.nodes[adjacent[u][0]].batch, b = complex.nodes[adjacent[u][1]].batch;
      regular = std::min(a, b) < complex.nodes[u].batch && complex.nodes[u].batch < std::max(a, b);
    }
    if (portal[u] || !regular) { ids[u] = result.values.size(); result.values.push_back(complex.nodes[u].value); }
  }
  for (unsigned i = 0; i < 8; ++i) result.corners[i] = ids[complex.vertexNodes[i]];
  for (int face = 0; face < 6; ++face) if (faceNodes[face] >= 0) result.faces[face] = ids[faceNodes[face]];
  for (unsigned u = 0; u < ids.size(); ++u) if (ids[u] >= 0) for (unsigned next : adjacent[u]) {
    unsigned previous = u;
    while (ids[next] < 0) { const auto n = adjacent[next][0] == previous ? adjacent[next][1] : adjacent[next][0]; previous = next; next = n; }
    if (u < next) result.edges.push_back({unsigned(ids[u]), unsigned(ids[next])});
  }
  return result;
}
} // namespace
TrilinearCellKernel trilinearCellKernel(const std::array<float, 8> &values) {
  return compileKernel(values, false);
}
TrilinearCellKernel trilinearCellKernelReference(const std::array<float, 8> &values) {
  return compileKernel(values, true);
}
} // namespace topology::detail
