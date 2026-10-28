#include "topology/medical/TrilinearCellGraph.hpp"
#include <algorithm>

namespace topology {
TrilinearCellGraph trilinearCellGraph(const TrilinearCell &cell) {
  const auto body = trilinearBodySaddles(cell);
  if (body.status != CriticalPointStatus::Resolved)
    return {body.status, {}, {}};
  std::array<FaceSaddleResult, 6> faces;
  for (int a = 0; a < 3; ++a)
    for (int side = 0; side < 2; ++side) {
      faces[2*a + side] = trilinearFaceSaddle(cell, a, side);
      if (faces[2*a + side].status != CriticalPointStatus::Resolved)
        return {faces[2*a + side].status, {}, {}};
    }
  TrilinearCellGraph graph;
  using Kind = TrilinearCellGraph::Vertex::Kind;
  for (int i = 0; i < 8; ++i) {
    const glm::dvec3 p(i & 1, (i >> 1) & 1, (i >> 2) & 1);
    graph.vertices.push_back({Kind::Corner, {p, cell.value(p), 0}, -1});
    for (int a = 0; a < 3; ++a)
      if (!(i & (1 << a)))
        graph.edges.push_back({static_cast<unsigned>(i),
                               static_cast<unsigned>(i | (1 << a))});
  }
  for (int face = 0; face < 6; ++face)
    if (faces[face].saddle) {
      const unsigned id = graph.vertices.size();
      graph.vertices.push_back({Kind::Face, *faces[face].saddle, face});
      // On a bilinear saddle, each coordinate line through it is constant.
      // Continue to a boundary edge, then monotonically to any face corner.
      for (unsigned i = 0; i < 8; ++i)
        if (int((i >> (face / 2)) & 1) == face % 2)
          graph.edges.push_back({id, i});
    }
  for (const auto &saddle : body.saddles) {
    const unsigned id = graph.vertices.size();
    graph.vertices.push_back({Kind::Body, saddle, -1});
    // Each axis line through a stationary point is constant. Continue on each
    // incident boundary face along descending/ascending coordinate segments.
    // Never substitute a cell-wide min/max, which may be on a different path.
    for (int a = 0; a < 3; ++a)
      for (int side = 0; side < 2; ++side) {
        auto low = saddle.position;
        low[a] = side;
        auto high = low;
        for (int k = 1; k <= 2; ++k) {
          const int b = (a + k) % 3;
          auto candidate = low;
          low[b] = 0;
          candidate[b] = 1;
          if (cell.value(low) > cell.value(candidate))
            low = candidate;
          candidate = high;
          high[b] = 0;
          candidate[b] = 1;
          if (cell.value(high) < cell.value(candidate))
            high = candidate;
        }
        for (auto p : {low, high})
          graph.edges.push_back({id, static_cast<unsigned>(p.x + 2*p.y + 4*p.z)});
      }
  }
  for (auto &edge : graph.edges)
    if (edge[0] > edge[1])
      std::swap(edge[0], edge[1]);
  std::sort(graph.edges.begin(), graph.edges.end());
  graph.edges.erase(std::unique(graph.edges.begin(), graph.edges.end()),
                    graph.edges.end());
  return graph;
}
} // namespace topology
