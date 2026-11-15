#include "topology/medical/RegionSelection.hpp"
#include "topology/medical/SliceRegion.hpp"
#include <iostream>

using namespace topology;
namespace {
void require(bool value, const char *message) {
  if (!value) throw std::runtime_error(message);
}
}
int main() try {
  ContourBranches hierarchy(Graph{});
  hierarchy.branches.resize(5);
  hierarchy.branches[0].parent = 2;
  hierarchy.branches[1].parent = 2;
  hierarchy.branches[2].parent = 4;
  hierarchy.branches[3].parent = 4;
  const std::vector<unsigned> representatives{2, 2, 2, 4, 4};
  RegionSelection selection;
  selection.reset(5);
  selection.edit(regionScopeMask(5, {0, 0, 1}, RegionScope::Own), RegionEdit::Replace);
  require(selection.ids() == std::vector<unsigned>({0, 1}), "Union did not deduplicate IDs");
  selection.edit(regionScopeMask(5, {2}, RegionScope::Subtree, &hierarchy), RegionEdit::Replace);
  require(selection.ids() == std::vector<unsigned>({0, 1, 2}), "Subtree omitted descendants");
  selection.edit(regionScopeMask(5, {0}, RegionScope::Own), RegionEdit::Remove);
  require(selection.ids() == std::vector<unsigned>({1, 2}), "Own removal affected another region");
  require(selection.undo() && selection.count() == 3 && !selection.undo(), "Undo did not restore one edit");
  selection.edit(regionScopeMask(5, {3}, RegionScope::VisibleGroup, &hierarchy, &representatives), RegionEdit::Add);
  require(selection.count() == 5, "Group expansion omitted a member");
  selection.edit(regionScopeMask(5, {4}, RegionScope::Subtree, &hierarchy), RegionEdit::Remove);
  require(selection.count() == 0, "Subtree removal left descendants");
  require(selection.undo() && selection.count() == 5, "Removal was not reversible");
  const auto saved = selection.mask;
  const auto otherDetail = hierarchy.representatives(1);
  (void)otherDetail;
  require(selection.mask == saved, "Display regrouping mutated snapshot");
  require(regionScopeMask(5, {4}, RegionScope::Own, &hierarchy) ==
      std::vector<uint8_t>({0, 0, 0, 0, 1}), "Own scope accidentally included descendants");
  bool rejected = false;
  try { regionScopeMask(5, {5}, RegionScope::Own); } catch (const std::out_of_range &) { rejected = true; }
  require(rejected, "Out-of-range region ID accepted");
  rejected = false;
  try { regionScopeMask(5, {0}, RegionScope::Subtree); } catch (const std::invalid_argument &) { rejected = true; }
  require(rejected, "Non-contour subtree invented a hierarchy");
  hierarchy.branches[0].parent = 0;
  rejected = false;
  try { regionScopeMask(5, {0}, RegionScope::Subtree, &hierarchy); }
  catch (const std::invalid_argument &) { rejected = true; }
  require(rejected, "Cyclic hierarchy accepted");
  selection.reset();
  require(selection.mask.empty() && selection.previous.empty(), "Reset retained old-domain IDs");
  unsigned visited = 0;
  const auto box = sliceRegionMatches(SliceRegion{{0, 0, 0}, {1, 1, 2}}, 3,
      [&](glm::ivec3 p) -> std::optional<unsigned> { ++visited; return unsigned(p.z); });
  require(visited == 12 && box == std::vector<uint8_t>({1, 1, 1}), "Box omitted native depth slices");
  std::cout << "PASS stable region unions, scopes, subtraction and undo\n";
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << '\n';
  return 1;
}
