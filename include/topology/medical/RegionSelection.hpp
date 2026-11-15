#pragma once
#include "topology/medical/ContourBranches.hpp"
#include <algorithm>
#include <stdexcept>

namespace topology {
enum class RegionScope { Own, VisibleGroup, Subtree };
enum class RegionEdit { Replace, Add, Remove };

// Snapshots original node/branch IDs. Display regrouping never changes a saved
// selection. Group and subtree expansion happen only at an explicit edit.
inline std::vector<uint8_t> regionScopeMask(std::size_t size,
    const std::vector<unsigned> &ids, RegionScope scope,
    const ContourBranches *hierarchy = nullptr,
    const std::vector<unsigned> *representative = nullptr) {
  std::vector<uint8_t> result(size, 0);
  for (auto id : ids) result.at(id) = 1;
  if (scope == RegionScope::Own) return result;
  if (!hierarchy || hierarchy->branches.size() != size)
    throw std::invalid_argument("Region scope requires a matching contour hierarchy");
  if (scope == RegionScope::VisibleGroup) {
    if (!representative || representative->size() != size)
      throw std::invalid_argument("Region group requires matching representatives");
    std::vector<uint8_t> groups(size, 0);
    for (auto id : ids) groups.at(representative->at(id)) = 1;
    for (std::size_t i = 0; i < size; ++i) result[i] = groups.at(representative->at(i));
  } else if (scope == RegionScope::Subtree) {
    // ContourBranches stores each parent after its children.
    for (std::size_t i = size; i-- > 0;) {
      const int parent = hierarchy->branches[i].parent;
      if (parent < -1 || (parent >= 0 && (std::size_t(parent) <= i || std::size_t(parent) >= size)))
        throw std::invalid_argument("Invalid ordered branch hierarchy");
      if (parent >= 0) result[i] |= result[parent];
    }
  } else throw std::invalid_argument("Invalid region scope");
  return result;
}

struct RegionSelection {
  std::vector<uint8_t> mask, previous;
  void reset(std::size_t size = 0) { mask.assign(size, 0); previous.clear(); }
  std::size_t count() const { return std::count(mask.begin(), mask.end(), uint8_t(1)); }
  std::vector<unsigned> ids() const {
    std::vector<unsigned> result;
    for (unsigned i = 0; i < mask.size(); ++i) if (mask[i]) result.push_back(i);
    return result;
  }
  void edit(const std::vector<uint8_t> &operand, RegionEdit action) {
    if (operand.size() != mask.size()) throw std::invalid_argument("Region selection size mismatch");
    if (action != RegionEdit::Replace && action != RegionEdit::Add && action != RegionEdit::Remove)
      throw std::invalid_argument("Invalid region edit");
    previous = mask;
    for (std::size_t i = 0; i < mask.size(); ++i) {
      if (action == RegionEdit::Replace) mask[i] = operand[i] != 0;
      else if (action == RegionEdit::Add) mask[i] |= operand[i] != 0;
      else if (action == RegionEdit::Remove) mask[i] &= operand[i] == 0;
    }
  }
  bool undo() {
    if (previous.empty()) return false;
    mask.swap(previous);
    previous.clear();
    return true;
  }
};
} // namespace topology
