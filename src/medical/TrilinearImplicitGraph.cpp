#include "TrilinearImplicitGraph.hpp"
#include "TrilinearCellKernel.hpp"
#include "TrilinearExact.hpp"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <future>
#include <thread>
#include <string>

namespace topology::detail {
TrilinearCriticalValue TrilinearImplicitGraph::value(Id id) const {
  if (id < nativeCount()) return {binary(source->density[id]), 0, 0};
  const Id ref = eventRefs.at(id - nativeCount());
  return ref & radicalTag ? radicals.at(ref & ~radicalTag) : TrilinearCriticalValue{rationals.at(ref), 0, 0};
}
int TrilinearImplicitGraph::compare(Id a, Id b) const {
  if (a < nativeCount() && b < nativeCount()) {
    const float x = source->density[a], y = source->density[b];
    return x < y ? -1 : x > y ? 1 : 0;
  }
  if (a >= nativeCount() && b >= nativeCount()) {
    const auto x = eventRefs.at(a - nativeCount()), y = eventRefs.at(b - nativeCount());
    if (!(x & radicalTag) && !(y & radicalTag)) {
      const auto &u = rationals.at(x), &v = rationals.at(y);
      return u < v ? -1 : u > v ? 1 : 0;
    }
  }
  return compareTrilinearCriticalValues(value(a), value(b));
}
TrilinearImplicitGraph trilinearImplicitGraph(const MedicalVolume &source,
    const TrilinearBuildOptions &options, const TrilinearEventObserver &observer) {
  using Id = TrilinearImplicitGraph::Id;
  constexpr auto absent = TrilinearImplicitGraph::absent;
  options.checkpoint(TrilinearBuildStage::Cells, 0, 0);
  if (options.kernelThreads > 64) throw std::invalid_argument("Expected at most 64 kernel workers");
  const TrilinearField field(source); // Validate the complete immutable field.
  const auto d = source.dimensions, cells = d - 1;
  const std::size_t total = std::size_t(cells.x)*cells.y*cells.z;
  if (source.density.size() >= absent)
    throw std::length_error("Native CT exceeds compact trilinear node IDs");
  TrilinearImplicitGraph result;
  result.source = &source;
  // Only one row/plane of face IDs survives: face identity is shared without
  // a map or a dense table for all three orientations in the entire CT.
  if (std::size_t(cells.x)*(std::size_t(cells.y) + 1) > options.maxGraphBytes/sizeof(Id))
    throw std::length_error("Trilinear face frontier budget exceeded");
  std::vector<Id> yFaces(cells.x, absent), zFaces(std::size_t(cells.x)*cells.y, absent);
  const std::size_t frontierBytes = (yFaces.capacity() + zFaces.capacity())*sizeof(Id);
  const auto allocated = [&] {
    return frontierBytes + result.allocatedBytes();
  };
  const auto reserve = [&](auto &vector, std::size_t required) {
    if (required <= vector.capacity()) return;
    const std::size_t transient = vector.additionalBytes(required);
    if (allocated() > options.maxGraphBytes || transient > options.maxGraphBytes - allocated())
      throw std::length_error("Trilinear graph container budget exceeded: " + std::to_string(allocated()) +
          " live bytes, " + std::to_string(transient) + " requested growth, " +
          std::to_string(result.eventRefs.size()) + " extra events");
    vector.reserve(required);
  };
  reserve(result.heads, source.density.size());
  result.heads.assign(source.density.size(), absent);
  const auto event = [&](const TrilinearCriticalValue &value, glm::ivec3 cell,
                         int face, const TrilinearCellKernel *kernel = nullptr) {
    if (result.size() >= absent) throw std::length_error("Trilinear graph node IDs exhausted");
    reserve(result.heads, result.size() + 1);
    reserve(result.eventRefs, result.eventRefs.size() + 1);
    const bool rational = value.b == 0 || value.d == 0;
    const auto index = rational ? result.rationals.size() : result.radicals.size();
    if (index >= TrilinearImplicitGraph::radicalTag)
      throw std::length_error("Trilinear exact payload IDs exhausted");
    if (rational) reserve(result.rationals, index + 1);
    else reserve(result.radicals, index + 1);
    const Id id = result.size();
    result.heads.push_back(absent);
    result.eventRefs.push_back(Id(index) | (rational ? 0 : TrilinearImplicitGraph::radicalTag));
    if (rational) result.rationals.push_back(value.a);
    else result.radicals.push_back(value);
    if (observer) observer(id, value, cell, face, kernel);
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
    // Incident cells share the same face-to-corner paths. Store each undirected
    // connection once rather than duplicating it once per incident widget.
    for (Id link = result.heads[a]; link != absent; link = result.links[link].next)
      if (result.links[link].target == b) return;
    if (result.links.size() > std::size_t(absent) - 2)
      throw std::length_error("Trilinear adjacency IDs exhausted");
    reserve(result.links, result.links.size() + 2);
    const Id link = result.links.size();
    result.links.push_back({b, result.heads[a]});
    result.links.push_back({a, result.heads[b]});
    result.heads[a] = link;
    result.heads[b] = link + 1;
  };
  constexpr std::size_t blockSize = 4096;
  std::vector<std::optional<TrilinearCellKernel>> prepared;
  const auto profileStart = std::chrono::steady_clock::now();
  TrilinearKernelProfile profile;
  const auto reportProfile = [&] {
    if (!options.kernelProfile) return;
    profile.coordinatorWallSeconds = std::max(0.,
        std::chrono::duration<double>(std::chrono::steady_clock::now() - profileStart).count() - profile.prepareWallSeconds);
    options.kernelProfile(profile);
  };
  const unsigned requested = options.kernelThreads ? options.kernelThreads :
      std::min(8u, std::max(1u, std::thread::hardware_concurrency()));
  const auto prepare = [&](std::size_t first) {
    const auto prepareStart = std::chrono::steady_clock::now();
    const auto count = std::min(blockSize, total - first);
    prepared.clear(); prepared.resize(count);
    struct Times { double filter = 0, kernel = 0; };
    std::vector<Times> timings(options.kernelProfile ? count : 0);
    const auto finishProfile = [&] {
      if (!options.kernelProfile) return;
      profile.cells += count;
      for (std::size_t i = 0; i < count; ++i) {
        profile.interiorCells += bool(prepared[i]);
        profile.filterWorkerSeconds += timings[i].filter;
        profile.kernelWorkerSeconds += timings[i].kernel;
      }
      profile.prepareWallSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - prepareStart).count();
      reportProfile();
    };
    const auto compile = [&](std::size_t index) {
      const auto id = first + index;
      const glm::ivec3 low(id % cells.x, (id / cells.x) % cells.y,
                           id / (std::size_t(cells.x)*cells.y));
      std::array<float, 8> values;
      for (unsigned i = 0; i < 8; ++i)
        values[i] = source.density[field.vertexIndex(low + glm::ivec3(i & 1, (i >> 1) & 1, (i >> 2) & 1))];
      if (!options.kernelProfile) {
        if (trilinearCellNeedsInterior(values)) prepared[index] = trilinearCellKernel(values);
      } else {
        const auto start = std::chrono::steady_clock::now();
        const bool interior = trilinearCellNeedsInterior(values);
        const auto filtered = std::chrono::steady_clock::now();
        if (interior) prepared[index] = trilinearCellKernel(values);
        timings[index] = {std::chrono::duration<double>(filtered - start).count(),
            interior ? std::chrono::duration<double>(std::chrono::steady_clock::now() - filtered).count() : 0};
      }
    };
    const auto workers = std::min(requested, unsigned((count + 255)/256));
    if (workers == 1) {
      for (std::size_t i = 0; i < count; ++i) {
        if (!(i % 64)) options.checkpoint(TrilinearBuildStage::Cells, first, total);
        compile(i);
      }
      finishProfile();
      return;
    }
    std::atomic<std::size_t> next{0};
    std::atomic<bool> stop{false};
    std::vector<std::future<void>> pending;
    try {
      for (unsigned worker = 0; worker < workers; ++worker)
        pending.push_back(std::async(std::launch::async, [&] {
          while (!stop.load()) {
            const auto i = next.fetch_add(1);
            if (i >= count) return;
            compile(i); // Disjoint output slot, immutable source, no callbacks.
          }
        }));
      for (auto &worker : pending) {
        while (worker.wait_for(std::chrono::milliseconds(50)) != std::future_status::ready)
          options.checkpoint(TrilinearBuildStage::Cells, first, total);
        options.checkpoint(TrilinearBuildStage::Cells, first, total);
        worker.get();
      }
    } catch (...) {
      stop = true;
      throw; // Futures join before their captured block state is destroyed.
    }
    finishProfile();
  };
  std::size_t visited = 0;
  std::vector<Id> ids; // Reuse the small local-to-global map across native cells.
  for (int z = 0; z < cells.z; ++z) {
    std::fill(yFaces.begin(), yFaces.end(), absent);
    for (int y = 0; y < cells.y; ++y) {
      Id xFace = absent;
      for (int x = 0; x < cells.x; ++x, ++visited) {
        if (!(visited % 4096)) options.checkpoint(TrilinearBuildStage::Cells, visited, total);
        if (!(visited % blockSize)) prepare(visited);
        const auto &cellKernel = prepared[visited % blockSize];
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
            if (!side && low[axis] > 0) {
              // Same four immutable native samples, same face: its canonical
              // event was already computed by the preceding incident cell.
              faceIds[face] = *frontiers[axis];
            } else if (cellKernel) {
              if (cellKernel->faces[face] >= 0)
                faceIds[face] = event(cellKernel->values[cellKernel->faces[face]], low, face);
            } else if (const auto scalar = trilinearCellFaceValue(values, face)) {
              faceIds[face] = event(*scalar, low, face);
            }
            if (side) *frontiers[axis] = faceIds[face];
          }
        }
        if (!cellKernel) {
          for (unsigned face = 0; face < 6; ++face) if (faceIds[face] != absent)
            for (unsigned i = 0; i < 8; ++i) if (((i >> (face / 2)) & 1) == face % 2)
              connect(faceIds[face], native[i]);
          continue;
        }
        const auto &kernel = *cellKernel;
        ids.assign(kernel.values.size(), absent);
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
          if (ids[i] == absent) ids[i] = event(kernel.values[i], low, -1, &kernel);
        for (const auto &edge : kernel.edges) connect(ids[edge[0]], ids[edge[1]]);
      }
    }
  }
  options.checkpoint(TrilinearBuildStage::Cells, total, total);
  reportProfile();
  return result;
}
} // namespace topology::detail
