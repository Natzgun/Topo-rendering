#pragma once
#include "TrilinearExact.hpp"
#include "topology/medical/TrilinearField.hpp"
#include <algorithm>

namespace topology::detail {
// Sign-invariant decomposition of two bilinear sheets along projected x.
// Even sections are event roots, odd sections are exact rational slab samples.
struct TrilinearProjection {
  int z, x, y;
  std::array<Rational, 8> values;
  std::array<std::array<Polynomial, 2>, 2> f;
  Polynomial resultant{};
  std::vector<ExactRoot> sections;

  TrilinearProjection(const TrilinearCell &cell, double level, bool upper,
                      int axis) : z(axis), x((axis + 1) % 3), y((axis + 2) % 3) {
    if (axis < 0 || axis > 2)
      throw std::invalid_argument("Expected projection axis 0..2");
    const Rational threshold = binary(level);
    for (int i = 0; i < 8; ++i) {
      values[i] = binary(cell.value({i & 1, (i >> 1) & 1, (i >> 2) & 1})) - threshold;
      if (upper)
        values[i] = -values[i];
    }
    std::vector<ExactRoot> events{{0, 0, 0}, {1, 0, 0}};
    const auto addRoots = [&](const Polynomial &p) {
      for (const auto &root : roots(p))
        if (compare(root, {0, 0, 0}) >= 0 && compare(root, {1, 0, 0}) <= 0)
          events.push_back(root);
    };
    for (int side = 0; side < 2; ++side)
      for (int row = 0; row < 2; ++row) {
        const unsigned corner = (side << z) | (row << y);
        f[side][row] = {values[corner],
                        Rational(values[corner | (1 << x)] - values[corner]), 0};
        addRoots(f[side][row]);
      }
    for (int i = 0; i < 2; ++i)
      for (int j = 0; j < 2; ++j)
        resultant[i + j] += f[0][0][i]*f[1][1][j] - f[1][0][i]*f[0][1][j];
    addRoots(resultant);
    std::sort(events.begin(), events.end(),
              [](const auto &a, const auto &b) { return compare(a, b) < 0; });
    events.erase(std::unique(events.begin(), events.end(),
                 [](const auto &a, const auto &b) { return compare(a, b) == 0; }),
                 events.end());
    for (std::size_t i = 0; i < events.size(); ++i) {
      if (i)
        sections.push_back({separator(events[i - 1], events[i]), 0, 0});
      sections.push_back(events[i]);
    }
  }
};

// Intersection of closed feasible intervals of two linear-in-y inequalities.
inline bool intervalsOverlap(int a0, int a1, int b0, int b1, int determinant) {
  if ((a0 > 0 && a1 > 0) || (b0 > 0 && b1 > 0))
    return false;
  if ((a0 <= 0 && b0 <= 0) || (a1 <= 0 && b1 <= 0))
    return true;
  return a0 <= 0 ? determinant >= 0 : determinant <= 0;
}
} // namespace topology::detail
