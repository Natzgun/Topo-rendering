#pragma once
#include "topology/medical/TrilinearBuild.hpp"
#include "topology/medical/TrilinearStationaryValues.hpp"
#include "TrilinearPagedVector.hpp"
#include <cstdint>
#include <limits>

namespace topology::detail {
struct TrilinearCellKernel;
// Borrows the unchanged native CT. Native six-neighbor edges are implicit;
// only additional certified local connections allocate adjacency entries.
struct TrilinearImplicitGraph {
  using Id = std::uint32_t;
  static constexpr Id absent = std::numeric_limits<Id>::max();
  static constexpr Id radicalTag = Id(1) << 31;
  struct Link { Id target, next; };
  const MedicalVolume *source = nullptr;
  TrilinearPagedVector<Id> eventRefs;
  TrilinearPagedVector<boost::multiprecision::cpp_rational, 8> rationals;
  TrilinearPagedVector<TrilinearCriticalValue, 8> radicals;
  TrilinearPagedVector<Id> heads;
  TrilinearPagedVector<Link> links;
  std::size_t nativeCount() const { return source->density.size(); }
  std::size_t size() const { return heads.size(); }
  std::size_t allocatedBytes() const {
    return heads.allocatedBytes() + links.allocatedBytes() + eventRefs.allocatedBytes() +
        rationals.allocatedBytes() + radicals.allocatedBytes();
  }
  TrilinearCriticalValue value(Id id) const;
  int compare(Id a, Id b) const;
  template <class F> void neighbors(Id id, F visit) const {
    if (id < nativeCount()) {
      const auto d = source->dimensions;
      const std::size_t stride[3]{1, std::size_t(d.x), std::size_t(d.x)*d.y};
      const int p[3]{int(id % d.x), int((id / d.x) % d.y), int(id / stride[2])};
      for (int axis = 0; axis < 3; ++axis) {
        if (p[axis]) visit(Id(id - stride[axis]));
        if (p[axis] + 1 < d[axis]) visit(Id(id + stride[axis]));
      }
    }
    for (Id link = heads[id]; link != absent; link = links[link].next) visit(links[link].target);
  }
};
// Serialized coordinator callback; kernel is borrowed only during the call.
// face=-1 denotes a local quotient widget, not necessarily a physical saddle.
using TrilinearEventObserver = std::function<void(TrilinearImplicitGraph::Id,
    const TrilinearCriticalValue &, glm::ivec3, int, const TrilinearCellKernel *)>;
TrilinearImplicitGraph trilinearImplicitGraph(const MedicalVolume &source,
    const TrilinearBuildOptions &options = {}, const TrilinearEventObserver &observer = {});
} // namespace topology::detail
