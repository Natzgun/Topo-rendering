#include "topology/medical/VolumeTopology.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <queue>
#include <stdexcept>

namespace topology {
namespace {
// Each occupied voxel is a closed cube. A common low-to-high diagonal on each
// shared face and the voxel center define twelve conforming tetrahedra per
// cube.
class Domain {
public:
  const OrganVolume &volume;
  glm::ivec3 dims;
  std::vector<int> corners, centers, source;
  std::vector<unsigned> logical;
  std::vector<float> values;
  explicit Domain(const OrganVolume &v, ScalarField field)
      : volume(v), dims(v.dimensions + 1),
        corners(static_cast<size_t>(dims.x) * dims.y * dims.z, -1),
        centers(v.mask.size(), -1) {
    for (unsigned i = 0; i < v.mask.size(); ++i)
      if (v.mask[i]) {
        const auto p = v.coordinates(i);
        for (int z = 0; z <= 1; ++z)
          for (int y = 0; y <= 1; ++y)
            for (int x = 0; x <= 1; ++x)
              corners[index(p + glm::ivec3(x, y, z))] = 0;
      }
    for (unsigned i = 0; i < corners.size(); ++i)
      if (corners[i] == 0) {
        const auto p = coordinates(i);
        double sum = 0;
        unsigned count = 0;
        for (int z = -1; z <= 0; ++z)
          for (int y = -1; y <= 0; ++y)
            for (int x = -1; x <= 0; ++x) {
              const auto q = p + glm::ivec3(x, y, z);
              if (inside(q) && v.mask[v.index(q)]) {
                sum += v.scalar[v.index(q)];
                ++count;
              }
            }
        const float value =
            field == ScalarField::Hounsfield
                ? static_cast<float>(sum / count)
                : (v.voxelToPatient * glm::vec4(glm::vec3(p) - 0.5f, 1)).z;
        corners[i] = static_cast<int>(values.size());
        logical.push_back(i);
        values.push_back(value);
        source.push_back(-1);
      }
    for (unsigned i = 0; i < v.mask.size(); ++i)
      if (v.mask[i]) {
        centers[i] = static_cast<int>(values.size());
        logical.push_back(static_cast<unsigned>(corners.size()) + i);
        values.push_back(v.scalar[i]);
        source.push_back(static_cast<int>(i));
      }
  }
  bool inside(glm::ivec3 p) const {
    return p.x >= 0 && p.y >= 0 && p.z >= 0 && p.x < volume.dimensions.x &&
           p.y < volume.dimensions.y && p.z < volume.dimensions.z;
  }
  unsigned index(glm::ivec3 p) const {
    return (p.z * dims.y + p.y) * dims.x + p.x;
  }
  glm::ivec3 coordinates(unsigned i) const {
    return {i % dims.x, (i / dims.x) % dims.y, i / (dims.x * dims.y)};
  }
  template <class F> void neighbors(unsigned id, F visit) const {
    const unsigned code = logical[id];
    if (code >= corners.size()) {
      const auto p =
          volume.coordinates(code - static_cast<unsigned>(corners.size()));
      for (int z = 0; z <= 1; ++z)
        for (int y = 0; y <= 1; ++y)
          for (int x = 0; x <= 1; ++x)
            visit(
                static_cast<unsigned>(corners[index(p + glm::ivec3(x, y, z))]));
      return;
    }
    const auto p = coordinates(code);
    for (int z = -1; z <= 0; ++z)
      for (int y = -1; y <= 0; ++y)
        for (int x = -1; x <= 0; ++x) {
          const auto q = p + glm::ivec3(x, y, z);
          if (inside(q) && centers[volume.index(q)] >= 0)
            visit(static_cast<unsigned>(centers[volume.index(q)]));
        }
    for (int a = 0; a < 3; ++a)
      for (int b = a; b < 3; ++b)
        for (int sign : {-1, 1}) {
          auto q = p;
          q[a] += sign;
          if (a != b)
            q[b] += sign;
          if (q.x < 0 || q.y < 0 || q.z < 0 || q.x >= dims.x || q.y >= dims.y ||
              q.z >= dims.z)
            continue;
          // A grid edge/face diagonal exists only when an occupied cube
          // contains it.
          const auto low = glm::max(p, q) - 1, high = glm::min(p, q);
          bool present = false;
          for (int z = low.z; z <= high.z && !present; ++z)
            for (int y = low.y; y <= high.y && !present; ++y)
              for (int x = low.x; x <= high.x; ++x) {
                const glm::ivec3 voxel(x, y, z);
                if (inside(voxel) && volume.mask[volume.index(voxel)]) {
                  present = true;
                  break;
                }
              }
          if (present)
            visit(static_cast<unsigned>(corners[index(q)]));
        }
  }
  // For a finite cubical subset of R^3: beta1 = beta0 +
  // bounded-complement-components - chi.
  void requireNoHandles(unsigned components) const {
    std::vector<uint8_t> edge(corners.size(), 0), face(corners.size(), 0);
    int64_t vertices = 0, edges = 0, faces = 0;
    for (int id : corners)
      vertices += id >= 0;
    for (unsigned i = 0; i < volume.mask.size(); ++i)
      if (volume.mask[i]) {
        const auto p = volume.coordinates(i);
        for (int a = 0; a < 3; ++a) {
          const int b = (a + 1) % 3, c = (a + 2) % 3;
          for (int u = 0; u <= 1; ++u)
            for (int w = 0; w <= 1; ++w) {
              auto q = p;
              q[b] += u;
              q[c] += w;
              auto &flags = edge[index(q)];
              if (!(flags & (1 << a))) {
                flags |= 1 << a;
                ++edges;
              }
            }
          for (int side = 0; side <= 1; ++side) {
            auto q = p;
            q[a] += side;
            auto &flags = face[index(q)];
            if (!(flags & (1 << a))) {
              flags |= 1 << a;
              ++faces;
            }
          }
        }
      }
    std::vector<uint8_t> seen(volume.mask.size(), 0);
    unsigned cavities = 0;
    for (unsigned i = 0; i < seen.size(); ++i)
      if (!seen[i] && !volume.mask[i]) {
        std::vector<unsigned> pending{i};
        seen[i] = 1;
        bool boundary = false;
        for (size_t k = 0; k < pending.size(); ++k) {
          const auto p = volume.coordinates(pending[k]);
          for (int a = 0; a < 3; ++a)
            for (int sign : {-1, 1}) {
              auto q = p;
              q[a] += sign;
              if (!inside(q)) {
                boundary = true;
                continue;
              }
              const unsigned n = volume.index(q);
              if (!seen[n] && !volume.mask[n]) {
                seen[n] = 1;
                pending.push_back(n);
              }
            }
        }
        if (!boundary)
          ++cavities;
      }
    const int64_t chi = vertices - edges + faces - volume.count;
    const int64_t beta1 = static_cast<int64_t>(components) + cavities - chi;
    if (beta1 != 0)
      throw std::runtime_error(
          "Contour tree unavailable: cubical organ has " +
          std::to_string(beta1) +
          " independent tunnels. Use Reeb preview; no cycles were removed.");
  }
};

struct Tree {
  std::vector<int> parent, first, next, previous, children;
  explicit Tree(size_t n)
      : parent(n, -1), first(n, -1), next(n, -1), previous(n, -1),
        children(n, 0) {}
  void attach(int child, int p) {
    parent[child] = p;
    next[child] = first[p];
    previous[child] = -1;
    if (first[p] >= 0)
      previous[first[p]] = child;
    first[p] = child;
    ++children[p];
  }
  void detach(int child) {
    const int p = parent[child];
    if (p < 0)
      return;
    if (previous[child] < 0)
      first[p] = next[child];
    else
      next[previous[child]] = next[child];
    if (next[child] >= 0)
      previous[next[child]] = previous[child];
    --children[p];
    parent[child] = next[child] = previous[child] = -1;
  }
  void erase(int node) {
    const int p = parent[node], child = first[node];
    if (child >= 0)
      detach(child);
    detach(node);
    if (child >= 0 && p >= 0)
      attach(child, p);
  }
};
unsigned root(std::vector<unsigned> &parent, unsigned u) {
  unsigned r = u;
  while (parent[r] != r)
    r = parent[r];
  while (u != r) {
    const unsigned next = parent[u];
    parent[u] = r;
    u = next;
  }
  return r;
}
Tree sweep(const Domain &domain, const std::vector<unsigned> &order,
           bool reverse) {
  Tree tree(order.size());
  std::vector<unsigned> parent(order.size());
  std::iota(parent.begin(), parent.end(), 0);
  std::vector<uint8_t> active(order.size(), 0);
  for (size_t k = 0; k < order.size(); ++k) {
    const unsigned u = order[reverse ? order.size() - 1 - k : k];
    active[u] = 1;
    domain.neighbors(u, [&](unsigned v) {
      if (!active[v])
        return;
      const unsigned r = root(parent, v);
      if (r != u) {
        tree.attach(static_cast<int>(r), static_cast<int>(u));
        parent[r] = u;
      }
    });
  }
  return tree;
}
} // namespace

ContourSegmentation volumeContourSegmentation(const OrganVolume &volume,
                                              ScalarField field,
                                              bool retainSamples) {
  if (!volume.count || volume.scalar.size() != volume.mask.size())
    throw std::invalid_argument(
        "Contour tree requires a nonempty scalar field");
  Domain domain(volume, field);
  const unsigned n = static_cast<unsigned>(domain.values.size());
  std::vector<unsigned> order(n);
  std::iota(order.begin(), order.end(), 0);
  for (float value : domain.values)
    if (!std::isfinite(value))
      throw std::invalid_argument("Nonfinite contour scalar");
  std::sort(order.begin(), order.end(), [&](unsigned a, unsigned b) {
    return domain.values[a] != domain.values[b]
               ? domain.values[a] < domain.values[b]
               : a < b;
  });
  auto join = sweep(domain, order, false);
  unsigned components = 0;
  for (int p : join.parent)
    components += p < 0;
  domain.requireNoHandles(components);
  auto split = sweep(domain, order, true);
  std::queue<unsigned> pending;
  for (unsigned i = 0; i < n; ++i)
    pending.push(i);
  std::vector<uint8_t> alive(n, 1);
  std::vector<std::pair<unsigned, unsigned>> arcs;
  unsigned removed = 0;
  while (!pending.empty()) {
    const unsigned u = pending.front();
    pending.pop();
    if (!alive[u])
      continue;
    Tree *primary = nullptr;
    if (!join.children[u] && join.parent[u] >= 0 && split.children[u] <= 1)
      primary = &join;
    else if (!split.children[u] && split.parent[u] >= 0 &&
             join.children[u] <= 1)
      primary = &split;
    else if (join.parent[u] < 0 && split.parent[u] < 0 && !join.children[u] &&
             !split.children[u]) {
      alive[u] = 0;
      ++removed;
      continue;
    }
    if (!primary)
      continue;
    arcs.emplace_back(u, static_cast<unsigned>(primary->parent[u]));
    const std::array<int, 4> affected{join.parent[u], split.parent[u],
                                      join.first[u], split.first[u]};
    join.erase(u);
    split.erase(u);
    alive[u] = 0;
    ++removed;
    for (int v : affected)
      if (v >= 0)
        pending.push(static_cast<unsigned>(v));
  }
  if (removed != n || arcs.size() + components != n)
    throw std::runtime_error("Contour-tree join/split combination failed; no "
                             "fallback tree was fabricated");
  // Collapse symbolic equal-value edges, then suppress regular degree-two
  // points.
  std::vector<unsigned> plateau(n);
  std::iota(plateau.begin(), plateau.end(), 0);
  for (auto [a, b] : arcs)
    if (domain.values[a] == domain.values[b])
      plateau[root(plateau, a)] = root(plateau, b);
  std::vector<std::vector<unsigned>> neighbors(n), members(n);
  for (unsigned i = 0; i < n; ++i)
    if (domain.source[i] >= 0)
      members[root(plateau, i)].push_back(
          static_cast<unsigned>(domain.source[i]));
  for (auto [a, b] : arcs) {
    a = root(plateau, a);
    b = root(plateau, b);
    if (a != b) {
      neighbors[a].push_back(b);
      neighbors[b].push_back(a);
    }
  }
  std::vector<int> nodeId(n, -1);
  ContourSegmentation segmentation;
  segmentation.field = field;
  segmentation.voxelRegions.resize(volume.mask.size());
  auto &graph = segmentation.graph;
  std::vector<ContourRegion> vertexRegions(retainSamples ? n : 0);
  const auto regular = [&](unsigned u) {
    if (neighbors[u].size() != 2)
      return false;
    const float f = domain.values[u], a = domain.values[neighbors[u][0]],
                b = domain.values[neighbors[u][1]];
    return (a < f && f < b) || (b < f && f < a);
  };
  for (unsigned i = 0; i < n; ++i)
    if (root(plateau, i) == i && !regular(i)) {
      GraphNode node;
      node.position.y = node.lower = node.upper = domain.values[i];
      node.label = neighbors[i].size() <= 1 ? "Extremum" : "Contour saddle";
      node.members = members[i];
      segmentation.nodeVoxels.push_back(members[i]);
      nodeId[i] = static_cast<int>(graph.nodes.size());
      if (retainSamples)
        vertexRegions[i] = {ContourRegion::Kind::Node,
                            static_cast<unsigned>(nodeId[i])};
      graph.nodes.push_back(std::move(node));
    }
  for (unsigned u = 0; u < n; ++u)
    if (nodeId[u] >= 0)
      for (unsigned start : neighbors[u]) {
        unsigned previous = u, current = start;
        std::vector<unsigned> interior;
        std::vector<unsigned> regularVertices;
        while (nodeId[current] < 0) {
          if (retainSamples)
            regularVertices.push_back(current);
          interior.insert(interior.end(), members[current].begin(),
                          members[current].end());
          const auto &adjacent = neighbors[current];
          const unsigned next =
              adjacent[0] == previous ? adjacent[1] : adjacent[0];
          previous = current;
          current = next;
        }
        if (nodeId[u] >= nodeId[current])
          continue;
        for (unsigned id : regularVertices)
          vertexRegions[id] = {ContourRegion::Kind::Arc,
                               static_cast<unsigned>(graph.edges.size())};
        // Keep exact open-arc ownership separate from legacy endpoint ROIs.
        std::vector<unsigned> region = members[u];
        region.insert(region.end(), interior.begin(), interior.end());
        region.insert(region.end(), members[current].begin(),
                      members[current].end());
        segmentation.arcVoxels.push_back(std::move(interior));
        graph.edges.push_back({static_cast<unsigned>(nodeId[u]),
                               static_cast<unsigned>(nodeId[current]),
                               {}});
        for (unsigned endpoint : {u, current}) {
          auto &node = graph.nodes[nodeId[endpoint]];
          node.members.insert(node.members.end(), region.begin(), region.end());
        }
      }
  for (auto &node : graph.nodes) {
    std::sort(node.members.begin(), node.members.end());
    node.members.erase(std::unique(node.members.begin(), node.members.end()),
                       node.members.end());
    double x = 0;
    for (unsigned id : node.members) {
      x += volume.coordinates(id).x;
      node.lower = std::min(node.lower, volume.scalar[id]);
      node.upper = std::max(node.upper, volume.scalar[id]);
    }
    node.position.x = node.members.empty()
                          ? 0.f
                          : static_cast<float>(
                                x / node.members.size() /
                                    std::max(1, volume.dimensions.x - 1) * 1.8 -
                                0.9);
  }
  for (auto &edge : graph.edges) {
    if (graph.nodes[edge.from].position.y > graph.nodes[edge.to].position.y)
      std::swap(edge.from, edge.to);
    edge.path = {graph.nodes[edge.from].position,
                 graph.nodes[edge.to].position};
  }
  if (graph.cycleRank() != 0 || graph.componentCount() != components)
    throw std::runtime_error("Contour forest invariant failed");
  const auto assign = [&](const auto &regions, ContourRegion::Kind kind) {
    for (unsigned r = 0; r < regions.size(); ++r)
      for (unsigned id : regions[r]) {
        auto &owner = segmentation.voxelRegions.at(id);
        if (!volume.mask[id] || owner.kind != ContourRegion::Kind::Outside)
          throw std::runtime_error(
              "Contour region ownership is not a partition");
        owner = {kind, r};
      }
  };
  assign(segmentation.nodeVoxels, ContourRegion::Kind::Node);
  assign(segmentation.arcVoxels, ContourRegion::Kind::Arc);
  for (unsigned i = 0; i < volume.mask.size(); ++i)
    if (volume.mask[i] &&
        segmentation.voxelRegions[i].kind == ContourRegion::Kind::Outside)
      throw std::runtime_error("Contour partition lost a native center");
  if (retainSamples) {
    for (unsigned i = 0; i < n; ++i)
      vertexRegions[i] = vertexRegions[root(plateau, i)];
    segmentation.dimensions = volume.dimensions;
    segmentation.corners = std::move(domain.corners);
    segmentation.centers = std::move(domain.centers);
    segmentation.values = std::move(domain.values);
    segmentation.vertexRegions = std::move(vertexRegions);
  }
  return segmentation;
}

ContourSegmentation::Interpolated
ContourSegmentation::interpolate(glm::vec3 p) const {
  if (centers.empty())
    throw std::logic_error("Continuous contour lookup data was not retained");
  for (int a = 0; a < 3; ++a)
    if (!std::isfinite(p[a]) || p[a] < -0.5f || p[a] > dimensions[a] - 0.5f)
      return {};
  // Boundary points use the first incident occupied cube in index order.
  glm::ivec3 cell(-1);
  const glm::ivec3 high = glm::ivec3(glm::floor(p + 0.5f));
  const glm::ivec3 low = glm::ivec3(glm::ceil(p - 0.5f));
  const auto index = [](glm::ivec3 q, glm::ivec3 dims) {
    return (q.z * dims.y + q.y) * dims.x + q.x;
  };
  for (int z = low.z; z <= high.z && cell.x < 0; ++z)
    for (int y = low.y; y <= high.y && cell.x < 0; ++y)
      for (int x = low.x; x <= high.x; ++x) {
        const glm::ivec3 q(x, y, z);
        if (x >= 0 && y >= 0 && z >= 0 && x < dimensions.x &&
            y < dimensions.y && z < dimensions.z &&
            centers[index(q, dimensions)] >= 0) {
          cell = q;
          break;
        }
      }
  if (cell.x < 0)
    return {};
  const glm::dvec3 local = glm::dvec3(p) - glm::dvec3(cell);
  int axis = 0;
  for (int a = 1; a < 3; ++a)
    if (std::abs(local[a]) > std::abs(local[axis]))
      axis = a;
  const int b = (axis + 1) % 3, c = (axis + 2) % 3;
  auto q = cell;
  q[axis] += local[axis] >= 0 ? 1 : 0;
  auto middle = q, end = q;
  ++middle[local[b] >= local[c] ? b : c];
  ++end[b];
  ++end[c];
  const std::array<unsigned, 4> ids{
      static_cast<unsigned>(centers[index(cell, dimensions)]),
      static_cast<unsigned>(corners[index(q, dimensions + 1)]),
      static_cast<unsigned>(corners[index(middle, dimensions + 1)]),
      static_cast<unsigned>(corners[index(end, dimensions + 1)])};
  const glm::dvec3 a = glm::dvec3(q - cell) - 0.5;
  const glm::dvec3 d = glm::dvec3(middle - cell) - 0.5;
  const glm::dvec3 e = glm::dvec3(end - cell) - 0.5;
  const auto w = glm::inverse(glm::dmat3(a, d, e)) * local;
  const float value = static_cast<float>(
      (1 - w.x - w.y - w.z) * values[ids[0]] + w.x * values[ids[1]] +
      w.y * values[ids[2]] + w.z * values[ids[3]]);
  unsigned lo = ids[0], hi = lo;
  for (unsigned id : ids) {
    if (values[id] < values[lo])
      lo = id;
    if (values[id] > values[hi])
      hi = id;
  }
  return {static_cast<int>(lo), static_cast<int>(hi), value};
}

ContourSegmentation::Sample ContourSegmentation::sample(glm::vec3 p) const {
  const auto interpolated = interpolate(p);
  if (interpolated.low < 0)
    return {};
  const unsigned lo = interpolated.low, hi = interpolated.high;
  const float value = interpolated.value;
  if (value == values[lo])
    return {vertexRegions[lo], value};
  if (value == values[hi])
    return {vertexRegions[hi], value};
  const unsigned nodes = graph.nodes.size();
  const auto key = [&](ContourRegion r) {
    return r.kind == ContourRegion::Kind::Node ? r.index : nodes + r.index;
  };
  const unsigned from = key(vertexRegions[lo]), to = key(vertexRegions[hi]);
  // Subdivide each arc by a virtual vertex: endpoints may themselves lie on
  // arcs.
  std::vector<std::vector<unsigned>> adjacent(nodes + graph.edges.size());
  for (unsigned i = 0; i < graph.edges.size(); ++i)
    for (unsigned endpoint : {graph.edges[i].from, graph.edges[i].to}) {
      adjacent[endpoint].push_back(nodes + i);
      adjacent[nodes + i].push_back(endpoint);
    }
  std::vector<int> previous(adjacent.size(), -1);
  std::vector<unsigned> pending{from};
  previous[from] = static_cast<int>(from);
  for (size_t i = 0; i < pending.size() && previous[to] < 0; ++i)
    for (unsigned next : adjacent[pending[i]])
      if (previous[next] < 0) {
        previous[next] = static_cast<int>(pending[i]);
        pending.push_back(next);
      }
  if (previous[to] < 0)
    throw std::runtime_error(
        "Tetrahedron spans disconnected contour components");
  for (unsigned current = to;;
       current = static_cast<unsigned>(previous[current])) {
    if (current < nodes) {
      if (graph.nodes[current].position.y == value)
        return {{ContourRegion::Kind::Node, current}, value};
    } else {
      const auto &edge = graph.edges[current - nodes];
      if (graph.nodes[edge.from].position.y < value &&
          value < graph.nodes[edge.to].position.y)
        return {{ContourRegion::Kind::Arc, current - nodes}, value};
    }
    if (current == from)
      break;
  }
  throw std::runtime_error("No contour region for interpolated PL sample");
}

Graph volumeContourTree(const OrganVolume &volume, ScalarField field) {
  return volumeContourSegmentation(volume, field).graph;
}
} // namespace topology
