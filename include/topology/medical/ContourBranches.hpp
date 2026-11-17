#pragma once
#include "topology/medical/ContourSegmentation.hpp"
#include <functional>

namespace topology {
struct ContourBranch {
  int parent = -1;
  unsigned depth = 0, extremum = 0, saddle = 0;
  float persistence = 0;
  std::vector<unsigned> arcs;
  long double pruningPriority = 0;
};
// Directional costs for an original arc. Reduction inherits the cost at each
// surviving endpoint (Carr et al. 2004, section 3.3), not a sum of priorities.
struct ContourPruningCost {
  long double towardFrom = 0, towardTo = 0;
};

// Persistence-ordered leaf pruning, with monotone degree-two collapses.
// A disconnected forest has one root per component; constant components have
// a zero-length root. Critical plateaus are owned by the surviving parent.
struct ContourBranches {
  std::vector<ContourBranch> branches;
  std::vector<unsigned> arcBranch, nodeBranch;
  explicit ContourBranches(const Graph &graph);
  // Separate scalar persistence from graph ordering (e.g. exact-height ranks).
  ContourBranches(const Graph &graph,
      const std::function<long double(unsigned, unsigned)> &persistenceBetween);
  ContourBranches(const Graph &graph,
      const std::function<long double(unsigned, unsigned)> &persistenceBetween,
      const std::function<bool(unsigned, unsigned)> &less,
      const std::function<void()> &checkpoint = {},
      const std::vector<ContourPruningCost> &costs = {});
  unsigned owner(ContourRegion region) const;
  unsigned locate(unsigned low, unsigned high, float value,
                  const Graph &graph) const;
  // Coarse display only: merge insignificant subtrees into visible ancestors.
  std::vector<unsigned> representatives(float minimumPersistence) const;
  Graph display(const Graph &graph, const std::vector<unsigned> &representative,
                std::vector<unsigned> &nodeIds,
                std::vector<unsigned> &edgeBranches) const;
};
} // namespace topology
