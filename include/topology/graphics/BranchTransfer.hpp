#pragma once
#include "topology/graphics/TransferFunction.hpp"
#include "topology/medical/ContourBranches.hpp"
#include <optional>

namespace topology {
// Sparse overrides: a missing TF inherits from the closest visible ancestor.
// Collapsing the display does not erase child edits or alter the scalar field.
struct BranchTransfer {
  std::vector<std::optional<TransferFunction>> overrides;
  std::vector<unsigned> representative;
  explicit BranchTransfer(const ContourBranches &tree)
      : overrides(tree.branches.size()),
        representative(tree.representatives(0)) {}
  int source(unsigned branch, const ContourBranches &tree) const {
    int current = static_cast<int>(representative.at(branch));
    while (current >= 0) {
      if (overrides.at(current))
        return current;
      current = tree.branches[current].parent;
    }
    return -1;
  }
};
} // namespace topology
