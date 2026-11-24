#include "topology/app/MedicalView.hpp"
#include <imgui.h>
#include <algorithm>
#include <cstdio>

namespace topology {
void MedicalView::clearPointFocus() {
  if (!pointFocus_) return;
  volumeRenderer_.select(organ_, nullptr);
  pointFocus_.reset();
}

void MedicalView::focusSlicePoint(glm::ivec3 seed) {
  if (!organ_.mask.at(organ_.index(seed))) return;
  setStudySeed(seed);
  labelSlice_.reset();
  labelLinkStatus_.clear();
  sliceRegion_.reset();
  regionOwners_.clear();
  if (!pointFocus_) select(-1);
  pointFocus_ = PointFocus{seed, PointScope::Local, {}};
  applyPointFocus(PointScope::Local);
}

void MedicalView::applyPointFocus(PointScope scope) {
  if (!pointFocus_) return;
  auto &focus = *pointFocus_;
  const auto point = inspectPoint(focus.seed);
  if (scope != PointScope::Local && !point) return;
  std::vector<unsigned> members;
  if (scope == PointScope::Local) {
    const float hu = organ_.density.at(organ_.index(focus.seed));
    focus.huLow = hu - pointHuTolerance_;
    focus.huHigh = hu + pointHuTolerance_;
    focus.radiusMm = pointRadiusMm_;
    const auto mask = selectHuInterval(organ_, focus.huLow, focus.huHigh, focus.seed, focus.radiusMm);
    for (unsigned i = 0; i < mask.size(); ++i)
      if (mask[i]) members.push_back(i);
  } else {
    for (unsigned i = 0; i < organ_.mask.size(); ++i) {
      if (!organ_.mask[i]) continue;
      if (scope == PointScope::Branch) {
        if (exploration_->nativeBranch.at(i) == point->branch) members.push_back(i);
      } else {
        const auto region = trilinear_->vertexRegions.at(i);
        if (region.kind == point->region.kind && region.index == point->region.index)
          members.push_back(i);
      }
    }
  }
  volumeRenderer_.selectBranch(-1);
  volumeRenderer_.select(organ_, &members, false);
  focus.scope = scope;
  focus.members = std::move(members);
  playing_ = false;
  studySelectionChanged();
  updateRegionHighlights();
}

void MedicalView::clearRegionSelection() {
  regionSelection_.reset(branches_ ? branches_->branches.size() : graph_.nodes.size());
  regionSelectionActive_ = false;
  selectedRegionIds_.clear();
  selectedRegionSamples_ = 0;
}

void MedicalView::editRegionSelection(const std::vector<unsigned> &ids,
                                     RegionEdit edit, RegionScope scope) {
  const auto size = branches_ ? branches_->branches.size() : graph_.nodes.size();
  if (regionSelection_.mask.size() != size) regionSelection_.reset(size);
  regionSelection_.edit(regionScopeMask(size, ids, scope, branches_.get(),
      branchTransfer_ ? &branchTransfer_->representative : nullptr), edit);
  applyRegionSelection();
}

void MedicalView::applyRegionSelection() {
  clearPointFocus();
  deactivateStudyBaseline();
  studySelectionChanged();
  selected_ = selectedBranch_ = graphSelectionAnchor_ = -1;
  playing_ = false;
  regionSelectionActive_ = true;
  selectedRegionIds_ = regionSelection_.ids();
  selectedRegionSamples_ = 0;
  // The CT reference slice is deliberately unchanged.
  volumeRenderer_.selectBranch(-1);
  if (branches_) {
    topologyRendering_ = true;
    volumeRenderer_.topologyEnabled(true);
    volumeRenderer_.select(organ_, nullptr);
    volumeRenderer_.selectBranches(regionSelection_.mask);
    for (unsigned i = 0; i < organ_.mask.size(); ++i) {
      selectedRegionSamples_ += regionSelection_.mask.at(exploration_->nativeBranch.at(i)) != 0;
    }
  } else {
    // Deduplicate overlapping Mapper memberships.
    std::vector<uint8_t> included(organ_.mask.size(), 0);
    for (auto id : selectedRegionIds_)
      for (auto member : graph_.nodes.at(id).members) included.at(member) = 1;
    std::vector<unsigned> members;
    for (unsigned i = 0; i < included.size(); ++i) if (included[i]) members.push_back(i);
    selectedRegionSamples_ = members.size();
    volumeRenderer_.select(organ_, members.empty() ? nullptr : &members);
  }
  updateRegionHighlights();
}

void MedicalView::updateSelectionHighlights() {
  if (studyBaselineActive_) {
    std::fill(regionNodeHighlights_.begin(), regionNodeHighlights_.end(), 0);
    std::fill(regionEdgeHighlights_.begin(), regionEdgeHighlights_.end(), 0);
    return;
  }
  if (!regionSelectionActive_) return;
  std::fill(regionNodeHighlights_.begin(), regionNodeHighlights_.end(), 0);
  std::fill(regionEdgeHighlights_.begin(), regionEdgeHighlights_.end(), 0);
  if (branches_) {
    std::vector<uint8_t> groups(branches_->branches.size(), 0);
    for (auto id : selectedRegionIds_) groups.at(branchTransfer_->representative.at(id)) = 1;
    for (unsigned e = 0; e < visibleBranches_.size(); ++e)
      if (groups.at(visibleBranches_[e])) {
        regionEdgeHighlights_[e] = 1;
        regionNodeHighlights_[visible_.edges[e].from] = 1;
        regionNodeHighlights_[visible_.edges[e].to] = 1;
      }
    for (unsigned n = 0; n < visibleNodes_.size(); ++n)
      regionNodeHighlights_[n] |= groups.at(branchTransfer_->representative.at(
          branches_->nodeBranch.at(visibleNodes_[n])));
  } else {
    for (unsigned n = 0; n < visibleNodes_.size(); ++n)
      regionNodeHighlights_[n] = regionSelection_.mask.at(visibleNodes_[n]);
    for (unsigned e = 0; e < visible_.edges.size(); ++e)
      regionEdgeHighlights_[e] = regionNodeHighlights_[visible_.edges[e].from] &&
                                 regionNodeHighlights_[visible_.edges[e].to];
  }
}

void MedicalView::regionSelectionEditor() {
  if (studyBaselineActive_)
    ImGui::TextWrapped("Viewing a HU comparator. The controls below edit/restore the saved topological union.");
  ImGui::TextWrapped("1. Click a CT sample or Shift-drag a rectangle. Ctrl-click a visible guide is optional.");
  if (trilinear_)
    ImGui::TextWrapped("2. Use Local TF to edit a region's color/transparency. "
        "Checkboxes only add/remove regions from the selection; they do not assign TFs.");
  else
    ImGui::TextWrapped("2. Add or remove linked regions to control what the DVR highlights.");
  if (sliceRegion_) {
    if (labelSlice_) {
      ImGui::TextWrapped("Guide link: one label component on one slice, not a whole 3D lesion.");
      if (ImGui::Button("Use rectangular box instead")) {
        labelSlice_.reset();
        linkSliceRegion();
      }
    } else {
      int slices[2]{sliceRegion_->low.z, sliceRegion_->high.z};
      ImGui::SetNextItemWidth(-1);
      if (ImGui::SliderInt2("##Box slice range", slices, 0, organ_.dimensions.z - 1, "k=%d")) {
        sliceRegion_->low.z = std::min(slices[0], slices[1]);
        sliceRegion_->high.z = std::max(slices[0], slices[1]);
        linkSliceRegion();
      }
      ImGui::TextWrapped("Box depth: k=%d..%d (inclusive, crop indices). The same x/y rectangle is used on every included slice.",
          sliceRegion_->low.z, sliceRegion_->high.z);
    }
  }
  std::vector<unsigned> linked;
  for (unsigned i = 0; i < regionOwners_.size(); ++i) if (regionOwners_[i]) linked.push_back(i);
  ImGui::Text("%zu original %s linked (including hidden detail)", linked.size(), branches_ ? "branches" : "nodes");
  if (branches_) {
    ImGui::SetNextItemWidth(-1);
    ImGui::TextUnformatted("Selection scope (not TF editing)");
    ImGui::Combo("##Region edit scope", &regionScope_, "Own branches\0Current display groups (snapshot)\0Subtrees (include descendants)\0");
    ImGui::TextWrapped("Scope applies to the next edit only. Changing graph detail does not change the saved selection.");
  }
  const auto scope = branches_ ? static_cast<RegionScope>(regionScope_) : RegionScope::Own;
  ImGui::BeginDisabled(linked.empty());
  if (ImGui::Button("Use linked regions")) editRegionSelection(linked, RegionEdit::Replace, scope);
  ImGui::SameLine();
  if (ImGui::Button("Add linked")) editRegionSelection(linked, RegionEdit::Add, scope);
  ImGui::SameLine();
  if (ImGui::Button("Remove linked")) editRegionSelection(linked, RegionEdit::Remove, scope);
  ImGui::EndDisabled();
  ImGui::TextUnformatted("Linked candidates");
  ImGui::BeginChild("Region candidates", {0, 100}, true);
  ImGuiListClipper clipper;
  clipper.Begin(int(linked.size()));
  while (clipper.Step()) for (int row = clipper.DisplayStart; row < clipper.DisplayEnd; ++row) {
    const auto id = linked[row];
    bool included = id < regionSelection_.mask.size() && regionSelection_.mask[id];
    char label[100];
    std::snprintf(label, sizeof(label), "%s %u", branches_ ? "Branch" :
        graph_.nodes.at(id).label.c_str(), id);
    if (ImGui::Checkbox(label, &included))
      editRegionSelection({id}, included ? RegionEdit::Add : RegionEdit::Remove, scope);
    if (trilinear_) {
      ImGui::SameLine();
      ImGui::PushID(int(id));
      if (ImGui::SmallButton("Local TF")) editingTransferBranch_ = int(id);
      ImGui::PopID();
    }
  }
  ImGui::EndChild();
  ImGui::Separator();
  ImGui::Text("Selection: %zu %s | %zu unique native samples", selectedRegionIds_.size(),
      branches_ ? "branches" : "nodes", selectedRegionSamples_);
  if (regionSelectionActive_ && selectedRegionIds_.empty())
    ImGui::TextWrapped("Empty selection: no focus is applied.");
  ImGui::BeginDisabled(!regionSelectionActive_ || selectedRegionIds_.empty());
  if (ImGui::Button("Focus + context")) {
    renderSettings_.contextOpacity = .15f;
    renderSettings_.desaturateContext = true;
  }
  ImGui::SameLine();
  if (ImGui::Button("Isolate selection")) {
    renderSettings_.contextOpacity = 0;
    renderSettings_.revealFocus = false;
  }
  if (branches_) {
    if (ImGui::Button("Include descendants"))
      editRegionSelection(selectedRegionIds_, RegionEdit::Add, RegionScope::Subtree);
    ImGui::TextWrapped("Selection does not create or edit a TF. Local TF beside a candidate edits only that original branch.");
  }
  ImGui::TextUnformatted("Selected original regions (uncheck to remove only that region)");
  // Snapshot the IDs because removing one rebuilds selectedRegionIds_.
  const auto ids = selectedRegionIds_;
  ImGui::BeginChild("Selected regions", {0, 90}, true);
  clipper.Begin(int(ids.size()));
  while (clipper.Step()) for (int row = clipper.DisplayStart; row < clipper.DisplayEnd; ++row) {
    bool keep = true;
    char label[100];
    std::snprintf(label, sizeof(label), "%s %u##selected", branches_ ? "Branch" : "Node", ids[row]);
    if (ImGui::Checkbox(label, &keep))
      editRegionSelection({ids[row]}, RegionEdit::Remove, RegionScope::Own);
  }
  ImGui::EndChild();
  ImGui::EndDisabled();
  ImGui::BeginDisabled(regionSelection_.previous.empty());
  if (ImGui::Button("Undo last region edit") && regionSelection_.undo()) applyRegionSelection();
  ImGui::EndDisabled();
  ImGui::SameLine();
  if (ImGui::Button("Clear selection")) select(-1);
  ImGui::TextWrapped("The CT slice stays unchanged by selection and attenuation. Hide Show graph for a wider CT workspace. Blue graph marks explain the selection; a coarse displayed group can be only partially selected. Guides and meshes remain independent references.");
  if (trilinear_ && editingTransferBranch_ >= 0) {
    ImGui::Separator();
    localTrilinearTransferEditor(unsigned(editingTransferBranch_));
  }
}
} // namespace topology
