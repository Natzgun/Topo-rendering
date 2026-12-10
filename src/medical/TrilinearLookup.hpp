#pragma once
#include "topology/medical/TrilinearContourTree.hpp"
#include <algorithm>
#include <numeric>

namespace topology::detail {
// Skew-binary jump pointers (Myers 1983) over lookupParent/lookupDepth: one
// extra ID per node, and any monotone ancestor search or level ancestor takes
// O(log n) steps. Parents are processed before children, in depth order.
inline void trilinearLookupJumps(TrilinearContourTree &tree) {
  const auto &parent = tree.lookupParent, &depth = tree.lookupDepth;
  const auto n = parent.size();
  auto &jump = tree.lookupJump;
  jump.assign(n, 0);
  if (!n) return;
  std::vector<std::size_t> offsets(*std::max_element(depth.begin(), depth.end()) + 2);
  for (auto d : depth) ++offsets[d + 1];
  std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
  std::vector<unsigned> byDepth(n);
  for (unsigned v = 0; v < n; ++v) byDepth[offsets[depth[v]]++] = v;
  for (unsigned v : byDepth) {
    const unsigned p = parent[v];
    if (p == v) { jump[v] = v; continue; }
    const unsigned j = jump[p];
    jump[v] = depth[p] - depth[j] == depth[j] - depth[jump[j]] ? jump[j] : p;
  }
}
} // namespace topology::detail
