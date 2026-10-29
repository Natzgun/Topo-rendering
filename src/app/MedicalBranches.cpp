#include "topology/app/MedicalView.hpp"
#include <imgui.h>
#include <algorithm>
#include <cstdio>

namespace topology {
void MedicalView::selectBranch(int branch) {
  selectedBranch_ = branch;
  selected_ = -1;
  if (trilinear_) {
    volumeRenderer_.selectBranch(branch);
    if (branch >= 0) {
      const auto extremum = branches_->branches.at(branch).extremum;
      for (unsigned i = 0; i < visibleNodes_.size(); ++i)
        if (visibleNodes_[i] == extremum) selected_ = int(i);
      const auto anchor = trilinear_->nodes[extremum].anchor;
      if (anchor < source_->density.size())
        slice_ = anchor / (std::size_t(organ_.dimensions.x)*organ_.dimensions.y);
    }
    playing_ = false;
    return; // Native branch highlighting uses GPU ownership, not a voxel mask.
  }
  volumeRenderer_.select(organ_, nullptr);
  volumeRenderer_.selectBranch(branch);
  if (branch < 0)
    return;
  const auto &b = branches_->branches.at(branch);
  for (unsigned i = 0; i < visibleNodes_.size(); ++i)
    if (visibleNodes_[i] == b.extremum)
      selected_ = static_cast<int>(i);
  std::vector<unsigned> slices(organ_.dimensions.z);
  for (unsigned i = 0; i < segmentation_->voxelRegions.size(); ++i) {
    const auto region = segmentation_->voxelRegions[i];
    if (region.kind != ContourRegion::Kind::Outside &&
        branchTransfer_->representative[branches_->owner(region)] ==
            static_cast<unsigned>(branch))
      ++slices[organ_.coordinates(i).z];
  }
  if (*std::max_element(slices.begin(), slices.end()) > 0)
    slice_ = static_cast<int>(std::max_element(slices.begin(), slices.end()) -
                              slices.begin());
  sweep_ = glm::clamp(
      (segmentation_->graph.nodes[b.extremum].position.y - organ_.minimum) /
          std::max(0.001f, organ_.maximum - organ_.minimum),
      0.f, 1.f);
  playing_ = false;
}

void MedicalView::branchEditor() {
  if (trilinear_) { trilinearBranchEditor(); return; }
  if (!showBranches_)
    return;
  ImGui::SetNextWindowSize({480, 570}, ImGuiCond_FirstUseEver);
  if (!ImGui::Begin("Topological branches", &showBranches_)) {
    ImGui::End();
    return;
  }
  ImGui::Checkbox("PL branch rendering", &topologyRendering_);
  ImGui::TextWrapped(
      "Persistence groups branches for display. Hidden children inherit their "
      "visible ancestor's TF; the original scalar field is preserved.");
  if (ImGui::SliderFloat("Minimum persistence", &persistence_, 0,
                         std::max(1.f, organ_.maximum - organ_.minimum))) {
    branchTransfer_->representative = branches_->representatives(persistence_);
    volumeRenderer_.branchTransfer(*segmentation_, *branches_,
                                   *branchTransfer_);
    filterGraph();
  }
  ImGui::SliderFloat(
      "TF window", &topologyWidth_, 1,
      field_ == 0 ? 4000.f : std::max(1.f, organ_.maximum - organ_.minimum));
  ImGui::SliderFloat("TF level", &topologyCenter_, organ_.minimum,
                     organ_.maximum);
  ImGui::TextDisabled(
      "Scalar units: %s. Right-click the slice or DVR to select.",
      field_ == 0 ? "HU" : "mm");
  std::vector<unsigned> visible;
  for (unsigned i = 0; i < branches_->branches.size(); ++i)
    if (branchTransfer_->representative[i] == i)
      visible.push_back(i);
  ImGui::Text("%zu / %zu branches", visible.size(), branches_->branches.size());
  ImGui::BeginChild("Branch list", {0, 130}, true);
  ImGuiListClipper clipper;
  clipper.Begin(static_cast<int>(visible.size()));
  while (clipper.Step())
    for (int row = clipper.DisplayStart; row < clipper.DisplayEnd; ++row) {
      const unsigned id = visible[row];
      const auto &b = branches_->branches[id];
      char label[100];
      std::snprintf(label, sizeof(label),
                    "Branch %u | depth %u | persistence %.2f", id, b.depth,
                    b.persistence);
      if (ImGui::Selectable(label, selectedBranch_ == static_cast<int>(id)))
        selectBranch(id);
    }
  ImGui::EndChild();
  if (selectedBranch_ >= 0) {
    ImGui::Separator();
    ImGui::SliderFloat("Context extinction", &renderSettings_.contextOpacity, 0,
                       1, "%.2f");
    ImGui::Checkbox("Reveal selected branch", &renderSettings_.revealFocus);
    if (renderSettings_.revealFocus) {
      ImGui::SliderFloat("Foreground transmittance",
                         &renderSettings_.focusTransmittance, 0.05f, 0.95f,
                         "%.2f");
      ImGui::TextWrapped("View-dependent transparency: only foreground on rays "
                         "reaching the selected branch is reduced. Anatomy is "
                         "not moved; target visibility is not guaranteed.");
    }
    if (ImGui::Button("Restore full context")) {
      renderSettings_.contextOpacity = 1;
      renderSettings_.revealFocus = false;
    }
    ImGui::TextDisabled(
        "Branches are topological regions, not anatomical labels.");
    const int source = branchTransfer_->source(selectedBranch_, *branches_);
    const auto &b = branches_->branches[selectedBranch_];
    ImGui::Text("Branch %d | parent %d | TF %s", selectedBranch_, b.parent,
                source < 0                  ? "global"
                : source == selectedBranch_ ? "local"
                                            : "inherited");
    if (b.parent >= 0 && ImGui::Button("Select parent"))
      selectBranch(b.parent);
    auto &override = branchTransfer_->overrides[selectedBranch_];
    bool changed = false;
    if (!override) {
      if (ImGui::Button("Create local TF")) {
        const int inherited =
            branchTransfer_->source(selectedBranch_, *branches_);
        override =
            inherited < 0 ? transfer_ : *branchTransfer_->overrides[inherited];
        changed = true;
      }
    } else {
      if (ImGui::Button("Inherit TF")) {
        override.reset();
        changed = true;
      }
      ImGui::SameLine();
      if (ImGui::Button("Hide branch")) {
        if (!override)
          override = transfer_;
        for (auto &point : override->points)
          point.a = 0;
        changed = true;
      }
    }
    if (override)
      for (int i = static_cast<int>(override->points.size()) - 1; i >= 0; --i) {
        ImGui::PushID(i);
        ImGui::Text("%.1f",
                    topologyCenter_ +
                        topologyWidth_ *
                            (float(i) / (override->points.size() - 1) - 0.5f));
        ImGui::SameLine(85);
        ImGui::SetNextItemWidth(170);
        changed |= ImGui::ColorEdit3("RGB", &override->points[i].x);
        ImGui::SameLine();
        ImGui::SetNextItemWidth(110);
        changed |=
            ImGui::SliderFloat("1/mm", &override->points[i].w, 0, 1, "%.3f");
        ImGui::PopID();
      }
    if (changed)
      volumeRenderer_.branchTransfer(*segmentation_, *branches_,
                                     *branchTransfer_);
  }
  ImGui::End();
}
} // namespace topology
