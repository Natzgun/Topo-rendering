#include "topology/medical/TrilinearContourTree.hpp"
#include "TrilinearExact.hpp"
#include <algorithm>

namespace topology {
TrilinearReferenceSample trilinearTreeSample(const TrilinearContourTree &tree,
    const TrilinearField &field, glm::dvec3 position) {
  if (field.dimensions() != tree.complex.dimensions)
    throw std::invalid_argument("Tree/sample grid dimensions differ");
  if (tree.nativeSource) return trilinearProductionSample(tree, position);
  glm::ivec3 lower;
  for (int a = 0; a < 3; ++a) {
    if (!std::isfinite(position[a]) || position[a] < 0 || position[a] > field.dimensions()[a] - 1)
      return {};
    lower[a] = std::min(int(std::floor(position[a])), field.dimensions()[a] - 2);
  }
  const auto local = position - glm::dvec3(lower);
  const auto cell = field.cell(lower);
  TrilinearRational value = 0;
  for (int i = 0; i < 8; ++i) {
    TrilinearRational weight = 1;
    for (int a = 0; a < 3; ++a) {
      const auto coordinate = detail::binary(local[a]);
      weight *= (i & (1 << a)) ? coordinate : TrilinearRational(1 - coordinate);
    }
    value += detail::binary(cell.value({i & 1, (i >> 1) & 1, (i >> 2) & 1}))*weight;
  }
  const auto &complex = tree.complex;
  const TrilinearCriticalValue height{value, 0, 0};
  auto it = std::lower_bound(complex.heights.begin(), complex.heights.end(), height,
      [](const auto &a, const auto &b) { return compareTrilinearCriticalValues(a, b) < 0; });
  const bool event = it != complex.heights.end() && compareTrilinearCriticalValues(*it, height) == 0;
  const std::size_t index = it - complex.heights.begin();
  if (!event && (index == 0 || index >= complex.heights.size()))
    throw std::logic_error("Trilinear point height outside the event range");
  const TrilinearRational low = event ? complex.cuts[index] : std::min(value, complex.cuts[index]);
  const TrilinearRational high = event ? complex.cuts[index + 1] : std::max(value, complex.cuts[index]);
  const auto band = trilinearBandComponents(field, low, high, tree.limits.maxEdgeTableBytes);
  const auto point = trilinearBandConnectivity(cell, low, high, 2, local);
  if (point.pointEdge < 0)
    throw std::logic_error("Trilinear point was lost in its own level band");
  const unsigned edge = point.pointEdge;
  const unsigned a = edge / 4, b = (a + 1) % 3, c = (a + 2) % 3;
  auto edgeLow = lower;
  edgeLow[b] += (edge % 4) & 1; edgeLow[c] += (edge % 4) >> 1;
  const auto anchor = band.component[trilinearGridEdgeIndex(field.dimensions(), a, edgeLow)];
  if (event) {
    for (unsigned node = 0; node < complex.nodes.size(); ++node)
      if (complex.nodes[node].batch == index && complex.nodes[node].anchor == anchor)
        return {tree.complexNodeRegions[node], value};
  } else {
    ContourRegion region;
    unsigned matches = 0;
    for (unsigned arc = 0; arc < complex.arcs.size(); ++arc)
      if (complex.arcs[arc].cut == index && band.component[complex.arcs[arc].anchor] == anchor) {
        region = tree.complexArcRegions[arc]; ++matches;
      }
    if (matches == 1)
      return {region, value};
  }
  throw std::logic_error("No unique contour region for exact trilinear point");
}
} // namespace topology
