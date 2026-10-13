#pragma once
#include "topology/geometry/Surface.hpp"

namespace topology {

struct LevelSegment {
    glm::vec3 a, b;
    unsigned component = 0;
};

struct LevelSet {
    std::vector<LevelSegment> segments;
    unsigned components = 0;
};

// Intersects the piecewise-linear mesh with y=height. Regular values give loops.
// At vertex-level ties we use a consistent half-open rule; critical slices may degenerate.
LevelSet extractLevelSet(const SurfaceMesh& mesh, float height);

} // namespace topology
