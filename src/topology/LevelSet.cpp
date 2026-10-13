#include "topology/topology/LevelSet.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>

namespace topology {

LevelSet extractLevelSet(const SurfaceMesh& mesh, float height) {
    LevelSet result;
    using Edge = std::pair<unsigned, unsigned>;
    std::map<Edge, unsigned> intersectionIds;
    std::vector<glm::vec3> points;
    std::vector<std::pair<unsigned, unsigned>> segments;
    // Trigonometric samples such as sin(pi) are not exactly zero. Snap their
    // signed heights consistently in BOTH classification and intersection identity.
    const float tolerance = 1e-6f * (mesh.maxHeight - mesh.minHeight);
    std::vector<float> signedHeights;
    for (const auto& vertex : mesh.vertices) {
        const float distance = vertex.position.y - height;
        signedHeights.push_back(std::abs(distance) <= tolerance ? 0.0f : distance);
    }
    const auto intersect = [&](unsigned a, unsigned b) {
        if (a > b) std::swap(a, b);
        const auto pa = mesh.vertices[a].position, pb = mesh.vertices[b].position;
        Edge key{a, b};
        // All edges ending exactly on a level vertex must share the same identity.
        if (signedHeights[a] == 0) key = {a, a};
        if (signedHeights[b] == 0) key = {b, b};
        const auto found = intersectionIds.find(key);
        if (found != intersectionIds.end()) return found->second;
        const unsigned id = static_cast<unsigned>(points.size());
        auto point = glm::mix(pa, pb, -signedHeights[a] / (signedHeights[b] - signedHeights[a]));
        point.y = height;
        points.push_back(point);
        intersectionIds.emplace(key, id);
        return id;
    };
    for (const auto& triangle : mesh.triangles) {
        std::vector<unsigned> hits;
        for (int i = 0; i < 3; ++i) {
            const unsigned a = triangle[i], b = triangle[(i + 1) % 3];
            if ((signedHeights[a] > 0) != (signedHeights[b] > 0))
                hits.push_back(intersect(a, b));
        }
        if (hits.size() == 2 && hits[0] != hits[1] &&
            glm::length(points[hits[0]] - points[hits[1]]) > 1e-7f)
            segments.emplace_back(hits[0], hits[1]);
    }
    std::vector<unsigned> parent(points.size());
    std::iota(parent.begin(), parent.end(), 0);
    const auto root = [&](unsigned v) {
        while (v != parent[v]) { parent[v] = parent[parent[v]]; v = parent[v]; }
        return v;
    };
    for (auto [a, b] : segments) parent[root(a)] = root(b);
    std::map<unsigned, unsigned> componentIds;
    for (auto [a, b] : segments) {
        const unsigned r = root(a);
        if (!componentIds.count(r)) componentIds[r] = static_cast<unsigned>(componentIds.size());
        result.segments.push_back({points[a], points[b], componentIds[r]});
    }
    result.components = static_cast<unsigned>(componentIds.size());
    return result;
}
} // namespace topology
