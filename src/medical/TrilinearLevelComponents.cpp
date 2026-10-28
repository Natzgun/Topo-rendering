#include "topology/medical/TrilinearLevelComponents.hpp"
#include "TrilinearExact.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace topology {
namespace {
std::size_t blockSize(glm::ivec3 dimensions, int axis) {
  --dimensions[axis];
  std::size_t size = 1;
  for (int a = 0; a < 3; ++a) {
    if (dimensions[a] < 1 || size > std::numeric_limits<std::size_t>::max() /
                                      static_cast<std::size_t>(dimensions[a]))
      throw std::invalid_argument("Invalid trilinear grid-edge dimensions");
    size *= dimensions[a];
  }
  return size;
}
} // namespace
std::size_t trilinearGridEdgeCount(glm::ivec3 dimensions) {
  for (int a = 0; a < 3; ++a)
    if (dimensions[a] < 2)
      throw std::invalid_argument("Grid edges require at least two samples per axis");
  std::size_t count = 0;
  for (int a = 0; a < 3; ++a) {
    const auto size = blockSize(dimensions, a);
    if (count > std::numeric_limits<std::size_t>::max() - size)
      throw std::overflow_error("Trilinear grid-edge count overflow");
    count += size;
  }
  return count;
}
std::size_t trilinearGridEdgeIndex(glm::ivec3 dimensions, int axis, glm::ivec3 low) {
  trilinearGridEdgeCount(dimensions);
  if (axis < 0 || axis > 2)
    throw std::invalid_argument("Expected grid-edge axis 0..2");
  auto extents = dimensions;
  --extents[axis];
  for (int a = 0; a < 3; ++a)
    if (low[a] < 0 || low[a] >= extents[a])
      throw std::out_of_range("Grid edge outside trilinear field");
  std::size_t offset = 0;
  for (int a = 0; a < axis; ++a)
    offset += blockSize(dimensions, a);
  return offset + (static_cast<std::size_t>(low.z)*extents.y + low.y)*extents.x + low.x;
}
TrilinearGridComponents trilinearBandComponents(const TrilinearField &field,
    const TrilinearRational &low, const TrilinearRational &high,
    std::size_t maxEdgeTableBytes) {
  if (low > high)
    throw std::invalid_argument("Global trilinear band bounds are reversed");
  TrilinearGridComponents result;
  result.dimensions = field.dimensions();
  const auto edges = trilinearGridEdgeCount(result.dimensions);
  if (edges > maxEdgeTableBytes / sizeof(std::size_t))
    throw std::length_error("Exact level-component edge table exceeds memory budget");
  result.component.assign(edges, TrilinearLevelComponents::absent);
  auto &parent = result.component;
  const auto root = [&](std::size_t i) {
    while (parent[i] != i) {
      parent[i] = parent[parent[i]];
      i = parent[i];
    }
    return i;
  };
  for (int z = 0; z < result.dimensions.z - 1; ++z)
    for (int y = 0; y < result.dimensions.y - 1; ++y)
      for (int x = 0; x < result.dimensions.x - 1; ++x) {
        ++result.visitedCells;
        const glm::ivec3 lower(x, y, z);
        const auto cell = field.cell(lower);
        std::array<double, 8> values;
        for (int i = 0; i < 8; ++i)
          values[i] = cell.value({i & 1, (i >> 1) & 1, (i >> 2) & 1});
        const auto bounds = std::minmax_element(values.begin(), values.end());
        if (high < detail::binary(*bounds.first) || low > detail::binary(*bounds.second))
          continue; // Multi-affinity puts the entire cell in its corner range.
        TrilinearBandConnectivity local;
        if (*bounds.first == *bounds.second) {
          local.component.fill(0);
          local.count = 1;
        } else {
          local = trilinearBandConnectivity(cell, low, high);
          ++result.exactCells;
        }
        std::array<std::size_t, 12> ids{};
        for (unsigned edge = 0; edge < 12; ++edge)
          if (local.component[edge] >= 0) {
            const int a = edge / 4, b = (a + 1) % 3, c = (a + 2) % 3;
            auto low = lower;
            low[b] += (edge % 4) & 1;
            low[c] += (edge % 4) >> 1;
            ids[edge] = trilinearGridEdgeIndex(result.dimensions, a, low);
            if (parent[ids[edge]] == TrilinearLevelComponents::absent)
              parent[ids[edge]] = ids[edge];
          }
        for (unsigned edge = 0; edge < 12; ++edge)
          if (local.component[edge] >= 0) {
            const auto a = root(ids[edge]), b = root(ids[local.component[edge]]);
            parent[std::max(a, b)] = std::min(a, b);
          }
      }
  for (std::size_t edge = 0; edge < edges; ++edge)
    if (parent[edge] != TrilinearLevelComponents::absent) {
      parent[edge] = root(edge);
      result.count += parent[edge] == edge;
    }
  return result;
}
TrilinearLevelComponents trilinearLevelComponents(const TrilinearField &field,
    double level, std::size_t maxEdgeTableBytes) {
  const auto exact = detail::binary(level);
  TrilinearLevelComponents result;
  static_cast<TrilinearGridComponents &>(result) =
      trilinearBandComponents(field, exact, exact, maxEdgeTableBytes);
  result.level = level;
  return result;
}
} // namespace topology
