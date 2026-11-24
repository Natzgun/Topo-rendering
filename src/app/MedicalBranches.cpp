#include "topology/app/MedicalView.hpp"
#include <imgui.h>
#include <algorithm>
#include <cstdio>

namespace topology {
void MedicalView::selectExplorationElement(unsigned id) {
  const int referenceSlice = slice_;
  if (branches_) {
    selectBranch(static_cast<int>(id));
  } else {
    const auto node = std::find(visibleNodes_.begin(), visibleNodes_.end(), id);
    if (node == visibleNodes_.end()) return;
    select(static_cast<int>(node - visibleNodes_.begin()));
  }
  // Exploring the graph around a tumor must not lose its reference CT slice.
  slice_ = referenceSlice;
}

std::vector<unsigned> MedicalView::explorationNeighbors() const {
  const int selected = selectedElement();
  std::vector<unsigned> neighbors;
  if (selected < 0) return neighbors;
  if (branches_) {
    const auto &branch = branches_->branches[selected];
    if (branch.parent >= 0) neighbors.push_back(branchTransfer_->representative[branch.parent]);
    for (unsigned id = 0; id < branches_->branches.size(); ++id)
      if (branchTransfer_->representative[id] == id && branches_->branches[id].parent >= 0 &&
          branchTransfer_->representative[branches_->branches[id].parent] == unsigned(selected)) neighbors.push_back(id);
  } else {
    for (const auto &edge : graph_.edges) {
      if (edge.from == unsigned(selected)) neighbors.push_back(edge.to);
      if (edge.to == unsigned(selected)) neighbors.push_back(edge.from);
    }
  }
  std::sort(neighbors.begin(), neighbors.end());
  neighbors.erase(std::unique(neighbors.begin(), neighbors.end()), neighbors.end());
  return neighbors;
}

void MedicalView::explorationEditor() {
  ImGui::SetNextWindowSize({std::min(480.f, ImGui::GetIO().DisplaySize.x - 32), 0}, ImGuiCond_Appearing);
  ImGui::SetNextWindowSizeConstraints({0, 0}, {ImGui::GetIO().DisplaySize.x - 24,
                                              ImGui::GetIO().DisplaySize.y - 24});
  if (!ImGui::BeginPopup("Explore topological regions")) return;
  // An already-open popup is not automatically relocated when the GLFW window
  // shrinks. Keep the region controls reachable without reopening the popup.
  const auto extent = ImGui::GetWindowSize();
  const auto position = ImGui::GetWindowPos();
  const auto display = ImGui::GetIO().DisplaySize;
  ImGui::SetWindowPos({std::clamp(position.x, 12.f, std::max(12.f, display.x - extent.x - 12)),
                       std::clamp(position.y, 12.f, std::max(12.f, display.y - extent.y - 12))});
  if (ImGui::RadioButton("Regions together", regionalWorkflow_)) regionalWorkflow_ = true;
  ImGui::SameLine();
  if (ImGui::RadioButton("One element", !regionalWorkflow_)) regionalWorkflow_ = false;
  if (regionalWorkflow_) {
    regionSelectionEditor();
    ImGui::EndPopup();
    return;
  }
  ImGui::TextWrapped("%s", branches_ ? "Explore contour branches" : mode_ == 0 ? "Explore Mapper cover components"
      : "Explore TTK superarcs and critical points");
  ImGui::TextWrapped("Ctrl-click a guide or Shift-drag a CT rectangle to find related elements. Select a match below, then use Selection... to isolate it or attenuate context.");
  if (!branches_) ImGui::TextWrapped("Right-click the CT slice to find all node memberships. Overlaps are listed, not assigned a unique owner. DVR point picking is available only for contour branches.");
  ImGui::TextWrapped("Connections describe this algorithm's graph, not physical distance or tissue identity. The reference CT slice stays fixed here.");
  if (mode_ == 0 && minimumSize_ > 0) {
    ImGui::TextWrapped("Some nodes may be hidden by Display min. voxels. Hidden matches are not discarded from the analysis.");
    if (ImGui::Button("Show all nodes")) { minimumSize_ = 0; filterGraph(); }
  }
  ImGui::Separator();
  ImGui::Text("%u visible linked %s", regionMatched_, branches_ ? "branches" : "nodes");
  if (!sliceRegion_) ImGui::TextWrapped("No CT region linked yet. You can also select an element in the graph.");
  else if (regionMatches_.empty()) ImGui::TextWrapped("No visible match; check the display filter and analysis domain.");
  else {
    if (ImGui::Button("Select first match")) selectExplorationElement(regionMatches_.front());
    ImGui::SameLine();
    if (ImGui::Button("Next match")) {
      const int selected = selectedElement();
      const auto current = std::find(regionMatches_.begin(), regionMatches_.end(), unsigned(selected));
      const auto next = current == regionMatches_.end() ? regionMatches_.begin() : std::next(current);
      selectExplorationElement(next == regionMatches_.end() ? regionMatches_.front() : *next);
    }
    ImGui::BeginChild("Linked elements", {0, 110}, true);
    ImGuiListClipper clipper;
    clipper.Begin(static_cast<int>(regionMatches_.size()));
    while (clipper.Step()) for (int row = clipper.DisplayStart; row < clipper.DisplayEnd; ++row) {
      const unsigned id = regionMatches_[row];
      char label[120];
      if (branches_) std::snprintf(label, sizeof(label), "Branch %u | persistence %.2f %s", id,
          branches_->branches[id].persistence, field_ == 0 ? "HU" : "mm");
      else std::snprintf(label, sizeof(label), "Node %u | %zu samples | %.2f .. %.2f %s", id,
          graph_.nodes[id].members.size(), graph_.nodes[id].lower, graph_.nodes[id].upper, field_ == 0 ? "HU" : "mm");
      if (ImGui::Selectable(label, selectedElement() == int(id), ImGuiSelectableFlags_DontClosePopups)) selectExplorationElement(id);
    }
    ImGui::EndChild();
  }
  const int selected = selectedElement();
  if (selected >= 0) {
    ImGui::Separator();
    ImGui::Text("Selected %s %d", branches_ ? "branch" : "node", selected);
    if (ImGui::Button("Focus graph") && selected_ >= 0)
      graphView_.focus(visible_.nodes[selected_].position, organ_.minimum, organ_.maximum);
    if (branches_) {
      ImGui::SameLine();
      if (ImGui::Button("Branch details / local TF")) showBranches_ = true;
    }
    const auto neighbors = explorationNeighbors();
    ImGui::TextUnformatted(branches_ ? "Adjacent visible hierarchy branches" : "Adjacent graph nodes");
    ImGui::BeginChild("Connected elements", {0, 100}, true);
    ImGuiListClipper clipper;
    clipper.Begin(static_cast<int>(neighbors.size()));
    while (clipper.Step()) for (int row = clipper.DisplayStart; row < clipper.DisplayEnd; ++row) {
      const unsigned id = neighbors[row];
      const bool hidden = !branches_ && std::find(visibleNodes_.begin(), visibleNodes_.end(), id) == visibleNodes_.end();
      char label[96];
      std::snprintf(label, sizeof(label), "%s %u%s", branches_ ? "Branch" : "Node", id, hidden ? " (hidden by display filter)" : "");
      ImGui::BeginDisabled(hidden);
      if (ImGui::Selectable(label, false, ImGuiSelectableFlags_DontClosePopups)) selectExplorationElement(id);
      ImGui::EndDisabled();
    }
    ImGui::EndChild();
    if (trilinear_) {
      ImGui::Separator();
      localTrilinearTransferEditor(unsigned(selected));
    }
  }
  ImGui::EndPopup();
}

void MedicalView::selectBranch(int branch) {
  clearPointFocus();
  deactivateStudyBaseline();
  studyMetrics_.reset();
  if (branch >= 0) studySelectionChanged();
  clearRegionSelection();
  updateRegionHighlights();
  selectedBranch_ = branch >= 0 && groupedGraph_ ? int(branchTransfer_->representative.at(branch)) : branch;
  selected_ = -1;
  graphSelectionAnchor_ = branch >= 0 ? int(branches_->branches.at(branch).extremum) : -1;
  volumeRenderer_.selectBranch(selectedBranch_);
  if (branch >= 0) {
    editingTransferBranch_ = branch;
    const auto extremum = branches_->branches.at(selectedBranch_).extremum;
    for (unsigned i = 0; i < visibleNodes_.size(); ++i)
      if (visibleNodes_[i] == extremum) selected_ = int(i);
  }
  playing_ = false;
}

void MedicalView::branchEditor() {
  if (trilinear_) trilinearBranchEditor();
}
} // namespace topology
