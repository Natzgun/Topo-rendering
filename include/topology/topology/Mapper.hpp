#pragma once
#include "topology/topology/Graph.hpp"

namespace topology {

struct MapperParameters {
    int intervals = 16;
    float overlap = 0.35f; // Fraction of each interval width, strictly below 0.5.
};

class MapperBuilder {
public:
    // Clusters are connected components of the induced mesh-vertex graph.
    // Edges join clusters sharing at least one original vertex ID.
    Graph build(const SurfaceMesh& mesh, MapperParameters parameters) const;
};

} // namespace topology
