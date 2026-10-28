#pragma once
#include "topology/medical/TrilinearCriticalPoints.hpp"

namespace topology {
// Local candidate for the join/split connectivity graph, not a contour tree.
// Edges encode monotone paths, not straight spatial segments. A non-resolved
// result is deliberately empty and must not be used as a topology fallback.
// Use trilinearConnectivity for authoritative per-level local connectivity.
struct TrilinearCellGraph {
  struct Vertex {
    enum class Kind { Corner, Face, Body };
    Kind kind;
    TrilinearSaddle event;
    int face = -1; // 2*normalAxis+side; canonical global key is separate.
  };
  CriticalPointStatus status = CriticalPointStatus::Resolved;
  std::vector<Vertex> vertices;
  std::vector<std::array<unsigned, 2>> edges;
};
TrilinearCellGraph trilinearCellGraph(const TrilinearCell &cell);
} // namespace topology
