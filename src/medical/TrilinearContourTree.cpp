#include "topology/medical/TrilinearContourTree.hpp"
#include <map>
#include <numeric>
#include <stdexcept>

namespace topology {
TrilinearContourComplex trilinearContourComplex(const TrilinearField &field,
    const TrilinearTreeLimits &limits) {
  const auto schedule = trilinearEventSchedule(field, limits.maxOccurrences);
  const auto batches = schedule.offsets.size() - 1;
  const auto dims = field.dimensions();
  const std::size_t cells = std::size_t(dims.x - 1)*(dims.y - 1)*(dims.z - 1);
  const auto passes = limits.maxCellVisits/cells;
  if (!passes || batches - 1 > (passes - 1)/2)
    throw std::length_error("Reference contour tree exceeds cell-visit budget");
  TrilinearContourComplex result;
  result.dimensions = dims;
  result.vertexNodes.resize(field.vertexIndex(dims - 1) + 1);
  for (std::size_t batch = 0; batch < batches; ++batch)
    result.heights.push_back(schedule.occurrences[schedule.offsets[batch]].value);
  // Extremal heights are native corner values, hence rational even when the
  // interior schedule contains irrational saddles.
  if (result.heights.front().b != 0 || result.heights.back().b != 0)
    throw std::logic_error("Full-box extrema must be native sample values");
  result.cuts.push_back(result.heights.front().a);
  for (std::size_t i = 1; i < batches; ++i)
    result.cuts.push_back(trilinearBetweenValues(result.heights[i - 1], result.heights[i]));
  result.cuts.push_back(result.heights.back().a);
  TrilinearGridComponents previous;
  std::map<std::size_t, unsigned> previousNodes;
  for (std::size_t batch = 0; batch < batches; ++batch) {
    auto current = trilinearBandComponents(field, result.cuts[batch], result.cuts[batch + 1],
                                           limits.maxEdgeTableBytes);
    std::map<std::size_t, unsigned> currentNodes;
    for (std::size_t edge = 0; edge < current.component.size(); ++edge)
      if (current.component[edge] == edge) {
        if (result.nodes.size() >= limits.maxNodes ||
            result.nodes.size() >= std::size_t(std::numeric_limits<int>::max()))
          throw std::length_error("Reference contour tree exceeds node budget");
        currentNodes.emplace(edge, result.nodes.size());
        result.nodes.push_back({result.heights[batch], batch, edge});
      }
    for (std::size_t i = schedule.offsets[batch]; i < schedule.offsets[batch + 1]; ++i) {
      const auto &event = schedule.occurrences[i];
      if (event.kind != TrilinearEventOccurrence::Kind::Vertex)
        continue;
      auto low = event.lower;
      if (low.x == dims.x - 1)
        --low.x;
      const auto edge = trilinearGridEdgeIndex(dims, 0, low);
      result.vertexNodes[field.vertexIndex(event.lower)] = currentNodes.at(current.component[edge]);
    }
    if (batch) {
      const auto level = trilinearBandComponents(field, result.cuts[batch], result.cuts[batch],
                                                 limits.maxEdgeTableBytes);
      std::map<std::size_t, std::pair<unsigned, unsigned>> incidence;
      for (std::size_t edge = 0; edge < level.component.size(); ++edge)
        if (level.component[edge] != TrilinearGridComponents::absent) {
          const auto pair = std::make_pair(previousNodes.at(previous.component[edge]),
                                           currentNodes.at(current.component[edge]));
          const auto inserted = incidence.emplace(level.component[edge], pair);
          if (!inserted.second && inserted.first->second != pair)
            throw std::logic_error("One level component has inconsistent band incidence");
        }
      for (const auto &[anchor, pair] : incidence)
        result.arcs.push_back({pair.first, pair.second, batch, anchor});
    }
    previous = std::move(current);
    previousNodes = std::move(currentNodes);
  }
  // The complete rectangular domain is contractible; its Reeb graph must be
  // a connected tree. Reject a bad incidence graph rather than cutting cycles.
  if (result.nodes.empty() || result.arcs.size() + 1 != result.nodes.size())
    throw std::logic_error("Trilinear band quotient is not a contour tree");
  std::vector<unsigned> parent(result.nodes.size());
  std::iota(parent.begin(), parent.end(), 0);
  const auto root = [&](unsigned i) {
    while (parent[i] != i) { parent[i] = parent[parent[i]]; i = parent[i]; }
    return i;
  };
  for (const auto &arc : result.arcs) {
    const auto a = root(arc.from), b = root(arc.to);
    if (a == b)
      throw std::logic_error("Trilinear band quotient contains a cycle");
    parent[a] = b;
  }
  return result;
}
} // namespace topology
