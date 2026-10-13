#include "topology/topology/Mapper.hpp"
#include <algorithm>
#include <cmath>
#include <queue>
#include <set>
#include <stdexcept>

namespace topology {

Graph MapperBuilder::build(const SurfaceMesh& mesh, MapperParameters parameters) const {
    if (parameters.intervals < 2 || parameters.intervals > 64 ||
        !std::isfinite(parameters.overlap) || parameters.overlap <= 0 || parameters.overlap >= 0.5f)
        throw std::invalid_argument("Mapper needs 2..64 intervals and 0 < overlap < 0.5");
    if (mesh.vertices.empty() || mesh.maxHeight <= mesh.minHeight)
        throw std::invalid_argument("Mapper requires a nonempty, nonconstant height field");

    Graph graph;
    const auto neighbors = mesh.adjacency();
    std::vector<std::vector<unsigned>> memberships(mesh.vertices.size());
    // n*w - (n-1)*overlap*w = total range.
    const float width = (mesh.maxHeight - mesh.minHeight) /
        (parameters.intervals - (parameters.intervals - 1) * parameters.overlap);
    const float step = width * (1 - parameters.overlap);
    for (int interval = 0; interval < parameters.intervals; ++interval) {
        const float lower = mesh.minHeight + interval * step;
        const float upper = interval + 1 == parameters.intervals ? mesh.maxHeight : lower + width;
        std::vector<bool> available(mesh.vertices.size(), false);
        for (unsigned v = 0; v < mesh.vertices.size(); ++v) {
            const float height = mesh.vertices[v].position.y;
            available[v] = height >= lower && height <= upper;
        }
        for (unsigned seed = 0; seed < mesh.vertices.size(); ++seed) {
            if (!available[seed]) continue;
            GraphNode node;
            node.interval = interval;
            node.lower = lower;
            node.upper = upper;
            node.label = "Cover " + std::to_string(interval + 1);
            glm::vec3 centroid(0);
            float radialMean = 0;
            std::queue<unsigned> pending;
            pending.push(seed);
            available[seed] = false;
            while (!pending.empty()) {
                const unsigned v = pending.front();
                pending.pop();
                node.members.push_back(v);
                centroid += mesh.vertices[v].position;
                const auto p = mesh.vertices[v].position;
                radialMean += std::sqrt(p.x * p.x + p.z * p.z);
                for (unsigned next : neighbors[v]) {
                    if (available[next]) {
                        available[next] = false;
                        pending.push(next);
                    }
                }
            }
            centroid /= static_cast<float>(node.members.size());
            radialMean /= static_cast<float>(node.members.size());
            // The tiny radial term separates concentric components of the horizontal torus.
            // Layout has no role in the cluster or edge computation.
            node.position = {centroid.x * 0.50f + (radialMean - 1.25f) * 0.65f, centroid.y};
            const unsigned id = static_cast<unsigned>(graph.nodes.size());
            for (unsigned v : node.members) memberships[v].push_back(id);
            graph.nodes.push_back(std::move(node));
        }
    }

    std::set<std::pair<unsigned, unsigned>> uniqueEdges;
    for (const auto& owners : memberships) {
        for (unsigned i = 0; i < owners.size(); ++i)
            for (unsigned j = i + 1; j < owners.size(); ++j)
                uniqueEdges.emplace(owners[i], owners[j]);
    }
    for (auto [from, to] : uniqueEdges)
        graph.edges.push_back({from, to, {graph.nodes[from].position, graph.nodes[to].position}});

    // Center each cover's nodes so x only encodes separation within that level.
    for (int interval = 0; interval < parameters.intervals; ++interval) {
        float mean = 0;
        unsigned count = 0;
        for (const auto& node : graph.nodes)
            if (node.interval == interval) { mean += node.position.x; ++count; }
        if (!count) continue;
        for (auto& node : graph.nodes)
            if (node.interval == interval) node.position.x -= mean / count;
    }
    for (auto& edge : graph.edges)
        edge.path = {graph.nodes[edge.from].position, graph.nodes[edge.to].position};
    return graph;
}
} // namespace topology
