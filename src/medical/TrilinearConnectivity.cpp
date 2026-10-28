#include "topology/medical/TrilinearConnectivity.hpp"
#include "TrilinearExact.hpp"
#include <algorithm>
#include <numeric>

namespace topology {
TrilinearConnectivity trilinearConnectivity(const TrilinearCell &cell,
    double level, bool upper, int projectionAxis) {
  using namespace detail;
  if (projectionAxis < 0 || projectionAxis > 2)
    throw std::invalid_argument("Expected projection axis 0..2");
  const int z = projectionAxis, x = (z + 1) % 3, y = (z + 2) % 3;
  const Rational threshold = binary(level);
  std::array<Rational, 8> values;
  for (int i = 0; i < 8; ++i) {
    values[i] = binary(cell.value({i & 1, (i >> 1) & 1, (i >> 2) & 1})) - threshold;
    if (upper)
      values[i] = -values[i];
  }
  // Project along z. Nonempty sublevel fibers project onto A(x,y)<=0 OR
  // B(x,y)<=0, the two bilinear boundary restrictions. Each fiber is connected.
  std::array<std::array<Polynomial, 2>, 2> f;
  std::vector<ExactRoot> events{{0, 0, 0}, {1, 0, 0}};
  for (int side = 0; side < 2; ++side)
    for (int row = 0; row < 2; ++row) {
      const unsigned corner = (side << z) | (row << y);
      f[side][row] = {values[corner],
                      Rational(values[corner | (1 << x)] - values[corner]), 0};
      for (const auto &root : roots(f[side][row]))
        if (compare(root, events[0]) >= 0 && compare(root, events[1]) <= 0)
          events.push_back(root);
    }
  // The two linear-in-y restrictions meet where their determinant vanishes.
  // Endpoint zeros plus this resultant partition x into sign-invariant slabs.
  Polynomial resultant{};
  for (int i = 0; i < 2; ++i)
    for (int j = 0; j < 2; ++j)
      resultant[i + j] += f[0][0][i]*f[1][1][j] - f[1][0][i]*f[0][1][j];
  for (const auto &root : roots(resultant))
    if (compare(root, {0, 0, 0}) >= 0 && compare(root, {1, 0, 0}) <= 0)
      events.push_back(root);
  std::sort(events.begin(), events.end(),
            [](const auto &a, const auto &b) { return compare(a, b) < 0; });
  events.erase(std::unique(events.begin(), events.end(),
               [](const auto &a, const auto &b) { return compare(a, b) == 0; }),
               events.end());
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
    int signs[2][2];
    for (int side = 0; side < 2; ++side) {
      for (int row = 0; row < 2; ++row)
        signs[side][row] = polynomialSign(f[side][row], sections[i]);
      active[2*i + side] = signs[side][0] <= 0 || signs[side][1] <= 0;
      if (i && active[2*i + side] && active[2*(i - 1) + side])
        join(2*i + side, 2*(i - 1) + side);
    }
    if (active[2*i] && active[2*i + 1]) {
      const bool sharedEndpoint = (signs[0][0] <= 0 && signs[1][0] <= 0) ||
                                  (signs[0][1] <= 0 && signs[1][1] <= 0);
      const int determinant = polynomialSign(resultant, sections[i]);
      const bool overlap = signs[0][0] <= 0 ? determinant >= 0 : determinant <= 0;
      if (sharedEndpoint || overlap)
        join(2*i, 2*i + 1);
    }
  }
  TrilinearConnectivity result;
  result.component.fill(-1);
  std::array<unsigned, 8> cornerRoots{};
  for (unsigned i = 0; i < 8; ++i)
    if (values[i] <= 0) {
      const unsigned section = (i & (1 << x)) ? sections.size() - 1 : 0;
      cornerRoots[i] = root(2*section + ((i >> z) & 1));
      int label = i;
      for (unsigned j = 0; j < i; ++j)
        if (result.component[j] >= 0 && cornerRoots[j] == cornerRoots[i]) {
          label = result.component[j];
          break;
        }
      result.component[i] = label;
      result.count += label == static_cast<int>(i);
    }
  return result;
}
TrilinearFaceConnectivity trilinearFaceConnectivity(const TrilinearCell &cell,
    int axis, int side, double level, bool upper) {
  if (axis < 0 || axis > 2 || side < 0 || side > 1)
    throw std::invalid_argument("Expected face axis 0..2 and side 0..1");
  std::array<double, 8> values;
  for (int i = 0; i < 8; ++i) {
    glm::dvec3 p(i & 1, (i >> 1) & 1, (i >> 2) & 1);
    p[axis] = side;
    values[i] = cell.value(p);
  }
  const auto full = trilinearConnectivity(TrilinearCell(values), level, upper, axis);
  TrilinearFaceConnectivity result;
  result.count = full.count;
  const int u = (axis + 1) % 3, v = (axis + 2) % 3;
  for (int i = 0; i < 4; ++i) {
    const int label = full.component[((i & 1) << u) | ((i >> 1) << v)];
    result.component[i] = label < 0 ? -1 : ((label >> u) & 1) + 2*((label >> v) & 1);
  }
  return result;
}
} // namespace topology
