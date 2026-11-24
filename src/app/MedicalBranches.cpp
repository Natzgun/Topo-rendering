#include "topology/app/MedicalView.hpp"
#include "topology/medical/BranchNavigation.hpp"
#include "topology/medical/ResearchSeries.hpp"
#include <chrono>
#include <filesystem>
#include <iostream>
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
  if (branch >= 0 && branches_ && !trunkSelectable_ && !trunkOnClick_ &&
      isContextBranch(*branches_, groupedGraph_ ? branchTransfer_->representative.at(branch) : unsigned(branch))) {
    reportTrunkClick();
    return;
  }
  navigationMessage_.clear();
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
    if (std::size_t(selectedBranch_) < branchSlices_.size() && branchSlices_[selectedBranch_] >= 0)
      slice_ = branchSlices_[selectedBranch_];
  }
  playing_ = false;
}

void MedicalView::applyRepresentatives(std::vector<unsigned> representative) {
  branchTransfer_->representative = std::move(representative);
  groupedGraph_ = false;
  for (unsigned b = 0; b < branchTransfer_->representative.size(); ++b)
    groupedGraph_ = groupedGraph_ || branchTransfer_->representative[b] != b;
  filterGraph();
  volumeRenderer_.branchTransfer(*exploration_, *branchTransfer_);
}

void MedicalView::expandSelected(unsigned branch, unsigned k) {
  auto representative = branchTransfer_->representative;
  const auto revealed = expandBranch(*exploration_, representative, branch,
                                     static_cast<TrilinearBranchCriterion>(std::min(trilinearCriterion_, 2)), k);
  navigationMessage_ = revealed.empty() ? "No hidden children left under branch " + std::to_string(branch) + "."
                                        : "Expanded branch " + std::to_string(branch) + ": " +
                                              std::to_string(revealed.size()) + " children now visible.";
  std::cout << navigationMessage_ << '\n';
  applyRepresentatives(std::move(representative));
}

void MedicalView::reportTrunkClick() {
  const auto [low, high] = contextValueRange(*trilinear_, *branches_);
  char text[256];
  std::snprintf(text, sizeof text, "Trunk (context): spans %.4g to %.4g %s. It is not selected, because it "
                "contains air, fat and soft tissue. Use 'Expand trunk' to reveal the structures merged into it.",
                low, high, source_ && !source_->analysisField.empty() ? "(analysis field)" : "HU");
  navigationMessage_ = text;
  std::cout << "Trunk click: context only (" << low << " to " << high << ")\n";
  selectedBranch_ = -1;
  volumeRenderer_.selectBranch(-1);
}

std::vector<float> MedicalView::edgeRibbonWidths() const {
  if (!trilinear_ && ttkModel_ && visibleBranches_.size() == visible_.edges.size()) {
    double low = INFINITY, high = 0;
    for (auto b : visibleBranches_) {
      const double v = ttkModel_->subtreeVolume.at(b);
      if (v > 0) low = std::min(low, v), high = std::max(high, v);
    }
    std::vector<float> widths;
    for (auto b : visibleBranches_) widths.push_back(branchRibbonWidth(ttkModel_->subtreeVolume[b], low, high));
    return widths;
  }
  if (!trilinear_ || !exploration_ || !branches_) return {};
  const auto branchOf = [&](unsigned e) -> unsigned {
    return groupedGraph_ ? visibleBranches_.at(e) : branches_->arcBranch.at(e);
  };
  if (groupedGraph_ ? visibleBranches_.size() != visible_.edges.size()
                    : branches_->arcBranch.size() != visible_.edges.size()) return {};
  long double low = INFINITY, high = 0;
  for (unsigned e = 0; e < visible_.edges.size(); ++e) {
    const auto volume = exploration_->measures.at(branchOf(e)).subtreeVolumeMm3;
    if (volume > 0) low = std::min(low, volume), high = std::max(high, volume);
  }
  std::vector<float> widths(visible_.edges.size());
  for (unsigned e = 0; e < widths.size(); ++e)
    widths[e] = branchRibbonWidth(exploration_->measures[branchOf(e)].subtreeVolumeMm3, low, high);
  return widths;
}

std::pair<std::vector<glm::vec4>, std::vector<glm::vec4>> MedicalView::graphColors() const {
  std::vector<glm::vec4> edges, nodes;
  if (nodeTransfers_.empty()) return {edges, nodes};
  const auto colorOf = [](const TransferFunction &t) { return glm::vec4(glm::vec3(t.points.front()), 1); };
  nodes.assign(visible_.nodes.size(), glm::vec4(0));
  for (unsigned i = 0; i < visibleNodes_.size() && i < nodes.size(); ++i)
    if (const auto it = nodeTransfers_.find(int(visibleNodes_[i])); it != nodeTransfers_.end()) nodes[i] = colorOf(it->second);
  edges.assign(visible_.edges.size(), glm::vec4(0));
  if (trilinear_ && branches_ && branchTransfer_) {
    // Same inheritance as the DVR: an edge shows the colour of its closest coloured ancestor.
    std::map<unsigned, glm::vec4> byBranch;
    for (const auto &[id, t] : nodeTransfers_) byBranch[branches_->nodeBranch.at(unsigned(id))] = colorOf(t);
    if (groupedGraph_ ? visibleBranches_.size() != edges.size() : branches_->arcBranch.size() != edges.size())
      return {edges, nodes};
    for (unsigned e = 0; e < edges.size(); ++e) {
      const auto source = branchTransfer_->source(groupedGraph_ ? visibleBranches_[e] : branches_->arcBranch[e], *branches_);
      if (const auto it = byBranch.find(unsigned(source)); source >= 0 && it != byBranch.end()) edges[e] = it->second;
    }
  } else if (ttkModel_ && visibleBranches_.size() == edges.size()) {
    // TTK: the colour covers the whole grouped branch, as in the DVR.
    std::map<unsigned, glm::vec4> byGroup;
    for (const auto &[id, t] : nodeTransfers_)
      byGroup[ttkRepresentative_.at(ttkModel_->branchOf.at(unsigned(id)))] = colorOf(t);
    for (unsigned e = 0; e < edges.size(); ++e)
      if (const auto it = byGroup.find(visibleBranches_[e]); it != byGroup.end()) edges[e] = it->second;
  }
  return {edges, nodes};
}

std::vector<uint8_t> MedicalView::contextEdges() const {
  if (!trilinear_ && ttkModel_ && visibleBranches_.size() == visible_.edges.size()) {
    std::vector<uint8_t> context(visible_.edges.size());
    for (unsigned e = 0; e < context.size(); ++e)
      context[e] = ttkModel_->branches->branches.at(visibleBranches_[e]).parent < 0;
    return context;
  }
  if (!trilinear_ && !graphTrunk_.empty()) { // TTK graphs: edges along the min..max path.
    std::vector<uint8_t> context(visible_.edges.size());
    for (unsigned e = 0; e < context.size(); ++e) {
      const auto a = visibleNodes_.at(visible_.edges[e].from), b = visibleNodes_.at(visible_.edges[e].to);
      context[e] = ttkTrunkNode(a) && ttkTrunkNode(b);
    }
    return context;
  }
  if (!trilinear_ || !branches_) return {};
  if (groupedGraph_ ? visibleBranches_.size() != visible_.edges.size()
                    : branches_->arcBranch.size() != visible_.edges.size()) return {};
  std::vector<uint8_t> context(visible_.edges.size());
  for (unsigned e = 0; e < context.size(); ++e)
    context[e] = isContextBranch(*branches_, groupedGraph_ ? visibleBranches_[e] : branches_->arcBranch[e]);
  return context;
}

void MedicalView::suggestionPanel() {
  if (!exploration_ || !branchTransfer_) return;
  if (!ImGui::CollapsingHeader("Suggested branches (no seed)", ImGuiTreeNodeFlags_DefaultOpen)) return;
  const char *rankings[]{"Persistence (HU)", "Subtree volume (mm^3)", "Subtree hypervolume"};
  ImGui::SetNextItemWidth(200);
  ImGui::Combo("Rank by", &suggestionRanking_, rankings, 3);
  ImGui::SameLine();
  ImGui::SetNextItemWidth(90);
  ImGui::SliderInt("k", &suggestionCount_, 1, 50);
  const auto suggestions = suggestBranches(*exploration_, branchTransfer_->representative,
      static_cast<TrilinearBranchCriterion>(suggestionRanking_), unsigned(suggestionCount_));
  ImGui::TextWrapped("Displayed branches other than the trunk, ranked at the current detail. "
                     "A suggestion is a topological region, not an organ.");
  for (auto b : suggestions) {
    const auto &m = exploration_->measures[b];
    char label[160];
    std::snprintf(label, sizeof label, "Branch %u | %.4g mm^3 | %.4g persistence", b,
                  double(m.subtreeVolumeMm3), double(m.persistenceHu));
    ImGui::PushID(int(b));
    if (ImGui::Selectable(label, selectedBranch_ == int(b))) selectBranch(int(b));
    ImGui::PopID();
  }
}

void MedicalView::exportSelectedSubtree() {
  namespace fs = std::filesystem;
  try {
    if (!exploration_ || !source_ || selectedBranch_ < 0) throw std::invalid_argument("Select a branch first");
    const auto box = exploration_->selectNative(unsigned(selectedBranch_), true);
    const auto ids = boxToSourceIds(box, organ_.dimensions, organ_.offset, source_->dimensions);
    ResearchSeries series{ResearchSequence::Ct, {}, source_->ctFile, source_->dimensions, source_->voxelToPatient,
                          std::vector<float>(source_->density.size())};
    SubtreeExportIdentity identity;
    identity.ctFile = source_->ctFile;
    identity.ctSha256 = researchFileSha256(source_->ctFile);
    identity.analysisField = source_->analysisField;
    const char *criteria[]{"persistence", "support-volume", "support-hypervolume"};
    identity.criterion = criteria[int(exploration_->constructionCriterion)];
    identity.branch = unsigned(selectedBranch_);
    identity.boxOffset = organ_.offset;
    identity.boxDimensions = organ_.dimensions;
    const auto stamp = std::chrono::duration_cast<std::chrono::seconds>(
        std::chrono::system_clock::now().time_since_epoch()).count();
    const fs::path folder = fs::path(source_->ctFile).parent_path() / "topology-exports";
    fs::create_directories(folder);
    const auto written = exportSubtreeMask(series, ids,
        folder / ("subtree-branch-" + std::to_string(selectedBranch_) + "-" + std::to_string(stamp) + ".nii.gz"),
        identity);
    subtreeExportStatus_ = "Saved " + std::to_string(written.voxels) + " voxels to " + written.mask.string();
    std::cout << subtreeExportStatus_ << '\n';
  } catch (const std::exception &e) { subtreeExportStatus_ = std::string("Export failed: ") + e.what(); }
}

void MedicalView::branchEditor() {
  if (trilinear_) trilinearBranchEditor();
}
} // namespace topology
