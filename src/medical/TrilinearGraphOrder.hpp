#pragma once
#include "TrilinearImplicitGraph.hpp"
#include <vector>

namespace topology::detail {
// Exact global order of the implicit graph: value, then graph ID. rank[id] is
// the order of id's exact value, equal ranks only for equal values, so later
// stages compare ranks instead of repeating rational/radical comparisons.
struct TrilinearGraphOrder {
  std::vector<TrilinearImplicitGraph::Id> order, rank;
};
// Native HU: counting order for integral fields, otherwise a float sort.
// Events: binary64 enclosures decide most comparisons; overlaps and ties fall
// back to the exact predicate, so the result equals the exact comparison sort.
TrilinearGraphOrder trilinearGraphOrder(const TrilinearImplicitGraph &graph,
                                        const TrilinearBuildOptions &options);
} // namespace topology::detail
