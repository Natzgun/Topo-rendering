#include "TrilinearImplicitGraph.hpp"
#include "TrilinearCellKernel.hpp"
#include "TrilinearExact.hpp"
#include <algorithm>

namespace topology::detail {
TrilinearCriticalValue TrilinearImplicitGraph::value(Id id) const {
  if (id < nativeCount()) return {binary(source->density[id]), 0, 0};
  return events.at(id - nativeCount());
}
int TrilinearImplicitGraph::compare(Id a, Id b) const {
  if (a < nativeCount() && b < nativeCount()) {
    const float x = source->density[a], y = source->density[b];
    return x < y ? -1 : x > y ? 1 : 0;
  }
  return compareTrilinearCriticalValues(value(a), value(b));
}
TrilinearImplicitGraph trilinearImplicitGraph(const MedicalVolume &source,
    const TrilinearBuildOptions &options) {
  using Id = TrilinearImplicitGraph::Id;
  constexpr auto absent = TrilinearImplicitGraph::absent;
  options.checkpoint(TrilinearBuildStage::Cells, 0, 0);
  const TrilinearField field(source); // Validate the complete immutable field.
  const auto d = source.dimensions, cells = d - 1;
  const std::size_t total = std::size_t(cells.x)*cells.y*cells.z;
  if (source.density.size() >= absent)
    throw std::length_error("Native CT exceeds compact trilinear node IDs");
  TrilinearImplicitGraph result;
  result.source = &source;
  // Only one row/plane of face IDs survives: face identity is shared without
  // a map or a dense table for all three orientations in the entire CT.
  std::vector<Id> yFaces(cells.x, absent), zFaces(std::size_t(cells.x)*cells.y, absent);
  const std::size_t frontierBytes = (yFaces.capacity() + zFaces.capacity())*sizeof(Id);
  const auto allocated = [&] {
    return frontierBytes + result.heads.capacity()*sizeof(Id) +
        result.events.capacity()*sizeof(TrilinearCriticalValue) +
        result.links.capacity()*sizeof(TrilinearImplicitGraph::Link);
  };
  const auto reserve = [&](auto &vector, std::size_t required) {
    if (required <= vector.capacity()) return;
    using T = typename std::decay_t<decltype(vector)>::value_type;
    const std::size_t capacity = std::max(required, vector.capacity() + vector.capacity()/2 + 1);
    const std::size_t extra = (capacity - vector.capacity())*sizeof(T);
    // Include the old buffer while vector::reserve allocates its replacement.
    const std::size_t transient = extra + vector.capacity()*sizeof(T);
    if (allocated() > options.maxGraphBytes || transient > options.maxGraphBytes - allocated())
      throw std::length_error("Trilinear graph container budget exceeded");
    vector.reserve(capacity);
  };
  reserve(result.heads, source.density.size());
  result.heads.assign(source.density.size(), absent);
  const auto event = [&](const TrilinearCriticalValue &value) {
    if (result.size() >= absent) throw std::length_error("Trilinear graph node IDs exhausted");
    reserve(result.heads, result.size() + 1);
    reserve(result.events, result.events.size() + 1);
    const Id id = result.size();
    result.heads.push_back(absent);
    result.events.push_back(value);
    return id;
  };
  const auto connect = [&](Id a, Id b) {
    if (a == b) return;
    // Native edges already have exact implicit adjacency.
    if (a < result.nativeCount() && b < result.nativeCount()) {
      const auto difference = a > b ? a - b : b - a;
      if ((difference == 1 && a / d.x == b / d.x) ||
          (difference == unsigned(d.x) && a / (std::size_t(d.x)*d.y) == b / (std::size_t(d.x)*d.y)) ||
          difference == std::size_t(d.x)*d.y) return;
    }
    if (result.links.size() > std::size_t(absent) - 2)
      throw std::length_error("Trilinear adjacency IDs exhausted");
    reserve(result.links, result.links.size() + 2);
    const Id link = result.links.size();
    result.links.push_back({b, result.heads[a]});
    result.links.push_back({a, result.heads[b]});
    result.heads[a] = link;
    result.heads[b] = link + 1;
  };
  std::size_t visited = 0;
  for (int z = 0; z < cells.z; ++z) {
    std::fill(yFaces.begin(), yFaces.end(), absent);
    for (int y = 0; y < cells.y; ++y) {
      Id xFace = absent;
      for (int x = 0; x < cells.x; ++x, ++visited) {
        if (!(visited % 4096)) options.checkpoint(TrilinearBuildStage::Cells, visited, total);
        const glm::ivec3 low(x, y, z);
        std::array<float, 8> values;
        std::array<Id, 8> native;
        for (unsigned i = 0; i < 8; ++i) {
          native[i] = field.vertexIndex(low + glm::ivec3(i & 1, (i >> 1) & 1, (i >> 2) & 1));
          values[i] = source.density[native[i]];
        }
        std::array<Id, 6> faceIds;
        faceIds.fill(absent);
        const std::size_t plane = std::size_t(y)*cells.x + x;
        Id *frontiers[3]{&xFace, &yFaces[x], &zFaces[plane]};
        for (int axis = 0; axis < 3; ++axis) {
          for (int side = 0; side < 2; ++side) {
            const int face = 2*axis + side;
            const auto scalar = trilinearCellFaceValue(values, face);
            if (!side && low[axis] > 0) {
              faceIds[face] = *frontiers[axis];
              if (bool(scalar) != (faceIds[face] != absent))
                throw std::logic_error("Incident cells disagree on a face portal");
            } else if (scalar) faceIds[face] = event(*scalar);
            if (side) *frontiers[axis] = faceIds[face];
          }
        }
        if (!trilinearCellNeedsInterior(values)) {
          for (unsigned face = 0; face < 6; ++face) if (faceIds[face] != absent)
            for (unsigned i = 0; i < 8; ++i) if (((i >> (face / 2)) & 1) == face % 2)
              connect(faceIds[face], native[i]);
          continue;
        }
        const auto kernel = trilinearCellKernel(values);
        std::vector<Id> ids(kernel.values.size(), absent);
        const auto portal = [&](unsigned local, Id global) {
          if (ids[local] == absent) ids[local] = global;
          else connect(ids[local], global); // Equal-height portal aliases.
        };
        for (unsigned i = 0; i < 8; ++i) portal(kernel.corners[i], native[i]);
        for (unsigned face = 0; face < 6; ++face) if (kernel.faces[face] >= 0) {
          if (faceIds[face] == absent) throw std::logic_error("Missing canonical shared-face portal");
          portal(kernel.faces[face], faceIds[face]);
        }
        for (unsigned i = 0; i < ids.size(); ++i)
          if (ids[i] == absent) ids[i] = event(kernel.values[i]);
        for (const auto &edge : kernel.edges) connect(ids[edge[0]], ids[edge[1]]);
      }
    }
  }
  options.checkpoint(TrilinearBuildStage::Cells, total, total);
  return result;
}
} // namespace topology::detail
