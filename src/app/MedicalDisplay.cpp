#include "topology/app/MedicalView.hpp"
#include "topology/medical/BranchNavigation.hpp"
#include "topology/topology/GraphLayout.hpp"
#include <imgui.h>
#include <algorithm>

namespace topology {
void MedicalView::anatomicalAppearance() {
  transfer_ = TransferFunction::softTissue();
  renderSettings_ = VolumeRenderSettings::anatomical().withSelectionFrom(renderSettings_);
  center_ = topologyCenter_ = 40;
  width_ = topologyWidth_ = 400;
  opacity_ = 1;
  volumeRenderer_.transferFunction(transfer_);
}

void MedicalView::analysisControls() {
  ImGui::TextUnformatted("TOPOLOGY");
  if (branches_) {
    ImGui::SameLine();
    if (ImGui::SmallButton("Edit branch TFs...")) showBranches_ = !showBranches_;
  }
  if (!graph_.nodes.empty()) {
    ImGui::SameLine();
    if (ImGui::SmallButton("Explore...")) openExploration_ = true;
  }
  if (trilinear_) {
    ImGui::SameLine();
    if (ImGui::SmallButton("Compare CT points...")) showPointInspection_ = true;
  }
  if (openExploration_) {
    ImGui::OpenPopup("Explore topological regions");
    openExploration_ = false;
  }
  explorationEditor();
  const bool unionSelected = regionSelectionActive_ && !selectedRegionIds_.empty();
  if (selected_ >= 0 || selectedBranch_ >= 0 || unionSelected || studyBaselineActive_ || pointFocus_) {
    ImGui::SameLine();
    if (ImGui::SmallButton("Clear ROI")) select(-1);
    ImGui::SameLine();
    if (ImGui::SmallButton("Selection...")) ImGui::OpenPopup("Selection display");
  }
  if (ImGui::BeginPopup("Selection display")) {
    if (pointFocus_) {
      const auto point = inspectPoint(pointFocus_->seed);
      const float hu = organ_.density.at(organ_.index(pointFocus_->seed));
      ImGui::Text("Seed: %.2f HU", hu);
      ImGui::SliderFloat("HU tolerance (+/-)", &pointHuTolerance_, 0, 500, "%.1f",
                         ImGuiSliderFlags_AlwaysClamp);
      ImGui::SliderFloat("Radius (mm)", &pointRadiusMm_, 0, 200, "%.1f",
                         ImGuiSliderFlags_AlwaysClamp);
      ImGui::TextDisabled("Radius 0 = no distance limit");
      if (ImGui::Button("Apply local focus")) applyPointFocus(PointScope::Local);
      if (point) {
        const bool arc = point->region.kind == ContourRegion::Kind::Arc;
        if (ImGui::Button(arc ? "Original arc" : "Critical node / plateau"))
          applyPointFocus(PointScope::OriginalRegion);
        if (ImGui::Button("Whole branch")) applyPointFocus(PointScope::Branch);
        if (ImGui::Button("Edit seed branch TF")) {
          editingTransferBranch_ = static_cast<int>(point->branch);
          showBranches_ = true;
          ImGui::CloseCurrentPopup();
        }
      }
      ImGui::Separator();
    }
    ImGui::BeginDisabled(selected_ < 0 && selectedBranch_ < 0 && !unionSelected &&
                         !studyBaselineActive_ && !pointFocus_);
    int selectionView = renderSettings_.contextOpacity >= 1.f ? 0
                        : renderSettings_.contextOpacity <= 0.f ? 2 : 1;
    if (ImGui::Combo("Selection view", &selectionView,
                     "Normal\0Focus + context\0Isolate region\0")) {
      renderSettings_.contextOpacity = selectionView == 0 ? 1.f
                                      : selectionView == 2 ? 0.f : .15f;
      if (selectionView != 1)
        renderSettings_.revealFocus = false;
    }
    if (selectionView == 1) {
      ImGui::SliderFloat("Context extinction", &renderSettings_.contextOpacity,
                         .01f, .99f, "%.2f");
      ImGui::Checkbox("Desaturate context", &renderSettings_.desaturateContext);
    }
    if (selectionView != 2) {
      ImGui::Checkbox("Reveal selected region", &renderSettings_.revealFocus);
      if (renderSettings_.revealFocus)
        ImGui::SliderFloat("Foreground transmittance",
                           &renderSettings_.focusTransmittance, .05f, .95f, "%.2f");
    }
    ImGui::TextDisabled("DVR only; CT slice remains a reference.");
    ImGui::TextDisabled("Reveal reduces foreground; visibility is not guaranteed.");
    ImGui::EndDisabled();
    ImGui::EndPopup();
  }
  ImGui::SetNextItemWidth(-10);
  ImGui::SliderFloat("##scalar", &sweep_, 0, 1, "Sweep %.3f");
  if (ImGui::Button(playing_ ? "Pause" : "Play")) {
    if (sweep_ >= 1)
      sweep_ = 0;
    playing_ = !playing_;
  }
  ImGui::SameLine();
  ImGui::Checkbox("Highlight scalar band", &band_);
  if (playing_) {
    sweep_ = std::min(1.f, sweep_ + ImGui::GetIO().DeltaTime * 0.10f);
    if (sweep_ >= 1)
      playing_ = false;
  }
  const float threshold = glm::mix(organ_.minimum, organ_.maximum, sweep_);
  ImGui::Text("f = %.2f %s | %s", threshold, scalarFieldUnit(static_cast<ScalarField>(field_)),
              mode_ == 5 ? "native trilinear" : mode_ == 0 ? "6-neighbor" : "TTK / PL");
  if (mode_ == 0) {
    ImGui::SetNextItemWidth(110);
    if (ImGui::SliderInt("Display min. voxels", &minimumSize_, 0, 512)) filterGraph();
    if (ImGui::IsItemHovered() || ImGui::IsItemFocused())
      ImGui::SetTooltip("Drawing only: hiding nodes can break paths. Set 0 to display the full graph.");
    ImGui::SameLine();
    ImGui::Text("%zu / %zu nodes", visible_.nodes.size(), graph_.nodes.size());
  }
  if (studyBaselineActive_) {
    ImGui::Text("%s: [%.2f, %.2f] HU | %zu samples", studyConnected_ ? "HU + connected" : "HU interval",
                appliedHuLow_, appliedHuHigh_, studyBaselineSamples_);
  } else if (pointFocus_) {
    const auto &focus = *pointFocus_;
    const char *label = focus.scope == PointScope::Local ? "Local" : focus.scope == PointScope::Branch
        ? "Whole branch" : "Original region";
    ImGui::Text("%s: %zu of %u voxels (%.2f%%)", label, focus.members.size(), organ_.count,
                100. * focus.members.size() / std::max(1u, organ_.count));
  } else if (regionSelectionActive_) {
    ImGui::Text("Region union: %zu elements | %zu unique samples",
                selectedRegionIds_.size(), selectedRegionSamples_);
  } else if (selectedBranch_ >= 0) {
    ImGui::Text("Branch %d | persistence %.2f", selectedBranch_,
                branches_->branches[selectedBranch_].persistence);
  } else if (selected_ >= 0) {
    const auto &node = visible_.nodes[selected_];
    ImGui::Text("%s %d: %zu voxels | [%.2f, %.2f]", node.label.c_str(),
                selected_, node.members.size(), node.lower, node.upper);
  }
}

void MedicalView::uploadPlMaterials() {
  if (plMaterials_.empty()) { volumeRenderer_.discreteMaterials({}, {}); return; }
  std::vector<unsigned> groups(organ_.mask.size());
  std::vector<glm::vec4> rows;
  for (const auto &[id, material] : plMaterials_) {
    rows.push_back(material);
    // With grouped TTK trees the colour covers the whole displayed branch group.
    const auto members = ttkModel_ ? groupMembers(graph_, *ttkModel_, ttkRepresentative_,
                                                  ttkRepresentative_.at(ttkModel_->branchOf.at(unsigned(id))))
                                   : graph_.nodes.at(id).members;
    for (const auto i : members) groups.at(i) = static_cast<unsigned>(rows.size());
  }
  volumeRenderer_.discreteMaterials(groups, rows);
}
void MedicalView::displayControls() {
  // Three columns (view | branches | selection) use the panel width instead of
  // stacking rows; the panel height then fits the tallest column.
  const auto &style = ImGui::GetStyle();
  const float gap = style.ItemSpacing.x * 3;
  const float x0 = ImGui::GetCursorPosX(), top = ImGui::GetCursorPosY();
  const float column = std::max(230.f, (ImGui::GetContentRegionAvail().x - 2 * gap) / 3);
  float bottom = top;
  float right = x0 + column;
  const auto beginColumn = [&](int i, const char *title) {
    const float x = x0 + i * (column + gap);
    right = x + column;
    ImGui::SetCursorPos({x, top});
    if (i) {
      const auto origin = ImGui::GetCursorScreenPos();
      ImGui::GetWindowDrawList()->AddLine({origin.x - gap * .5f, origin.y},
                                          {origin.x - gap * .5f, origin.y + ImGui::GetContentRegionAvail().y},
                                          ImGui::GetColorU32(ImGuiCol_Separator));
    }
    ImGui::BeginGroup();
    ImGui::PushTextWrapPos(right);
    ImGui::TextDisabled("%s", title);
  };
  const auto endColumn = [&] {
    ImGui::PopTextWrapPos();
    ImGui::EndGroup();
    bottom = std::max(bottom, ImGui::GetItemRectMax().y - ImGui::GetWindowPos().y + ImGui::GetScrollY());
  };

  beginColumn(0, "VIEW");
  ImGui::SetNextItemWidth(column - ImGui::CalcTextSize("Axial slice").x - style.ItemInnerSpacing.x);
  const int firstSlice = organ_.offset.z;
  int sourceSlice = firstSlice + slice_;
  if (ImGui::SliderInt("Axial slice", &sourceSlice, firstSlice, firstSlice + organ_.dimensions.z - 1))
    slice_ = sourceSlice - firstSlice;
  // Compare the acquired CT with the denoised field used to build the tree (slice only; the DVR
  // always shows the original HU).
  ImGui::BeginDisabled(!hasAnalysisField());
  ImGui::TextUnformatted("Slice");
  ImGui::SameLine();
  if (ImGui::RadioButton("Original", !sliceShowsAnalysisField())) sliceDenoised_ = false;
  ImGui::SameLine();
  if (ImGui::RadioButton("Denoised", sliceShowsAnalysisField())) sliceDenoised_ = true;
  ImGui::EndDisabled();
  if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
    ImGui::SetTooltip(hasAnalysisField() ? "Denoised: the analysis field the topology is computed on."
                                         : "No analysis field loaded. Start with --analysis-field to compare.");
  const float half = std::max(60.f, (column - ImGui::CalcTextSize("WindowLevel").x - 2 * style.ItemInnerSpacing.x -
                                     style.ItemSpacing.x) * .5f);
  ImGui::SetNextItemWidth(half);
  ImGui::SliderFloat("Window", &width_, 1, 2500, "%.0f HU");
  ImGui::SameLine();
  ImGui::SetNextItemWidth(half);
  ImGui::SliderFloat("Level", &center_, -1000, 1500, "%.0f HU");
  ImGui::BeginDisabled(!source_ || source_->organs.empty());
  ImGui::Checkbox("Reference annotations", &segmentationGuide_.enabled);
  ImGui::EndDisabled();
  // The trunk (root branch) covers air, fat and soft tissue; by default a click on it
  // only reports its range. This option lets a plain click select and show it.
  if (ImGui::Checkbox("Select trunk on click", &trunkOnClick_) && !trunkOnClick_) navigationMessage_.clear();
  endColumn();

  beginColumn(1, "BRANCHES");
  if (!trilinear_ && ttkModel_) {
    // Same detail model as the trilinear tree: group by subtree volume, expand locally.
    ImGui::SetNextItemWidth(column - ImGui::CalcTextSize("Visible branches").x - style.ItemInnerSpacing.x);
    if (ImGui::SliderInt("Visible branches##ttk", &visibleBudget_, 0, 1024, "%d", ImGuiSliderFlags_Logarithmic))
      applyTtkRepresentatives(budgetRepresentatives(*ttkModel_->branches, ttkMeasure(), unsigned(visibleBudget_)));
    const auto &h = ttkModel_->branches->branches;
    unsigned root = 0;
    for (unsigned b = 0; b < h.size(); ++b) if (h[b].parent < 0) root = b;
    const auto expand = [&](unsigned branch, unsigned k) {
      auto representative = ttkRepresentative_;
      const auto revealed = expandBranch(*ttkModel_->branches, ttkMeasure(), representative, branch, k);
      navigationMessage_.clear();
      std::cout << "Expanded TTK branch " << branch << ": " << revealed.size() << " children visible\n";
      applyTtkRepresentatives(std::move(representative));
    };
    if (ImGui::SmallButton("Expand trunk##ttk")) expand(root, 8);
    const int selectedId = selectedElement();
    if (selectedId >= 0) {
      ImGui::SameLine();
      if (ImGui::SmallButton("Expand selected (5 children)##ttk"))
        expand(ttkRepresentative_.at(ttkModel_->branchOf.at(unsigned(selectedId))), 5);
    }
  }
  coloredBranchList(right);
  endColumn();

  beginColumn(2, "SELECTION");
  const int id = selectedElement();
  if (id < 0 && comparisonDvr_ == 0) {
    ImGui::TextDisabled("Click a node or arc in the graph to select a branch.");
  } else {
    ImGui::SetNextItemWidth(column - ImGui::CalcTextSize("DVR context").x - style.ItemInnerSpacing.x);
    int view = renderSettings_.contextOpacity == 0 ? 2 : renderSettings_.revealFocus && renderSettings_.contextOpacity == 1 ? 3
               : renderSettings_.contextOpacity < 1 ? 1 : 0;
    if (ImGui::Combo("DVR context", &view, "Original context\0Attenuate context\0Isolate selection\0Reveal focus by ray\0")) {
      renderSettings_.contextOpacity = view == 2 ? 0.f : view == 1 ? .15f : 1.f;
      renderSettings_.revealFocus = view == 3;
    }
  }
  if (id >= 0) {
    const auto &node = visible_.nodes.at(selected_);
    if (trilinear_) {
      ImGui::TextWrapped("Node %d | %.1f HU | highlights its contour support", id, node.position.y);
    } else if (node.interval == GraphNode::superarcRegionInterval) {
      ImGui::TextWrapped("Node %d | superarc region | %zu voxels%s", id,
                         ttkModel_ ? selectionMembers_.size() : node.members.size(), ttkModel_ ? " (grouped)" : "");
      if (field_ == 2 && ImGui::IsItemHovered() && !node.members.empty())
        ImGui::SetTooltip("Local contrast range: [%.2f, %.2f] HU\nOriginal HU at first member: %.2f",
                          node.lower, node.upper, organ_.density.at(node.members.front()));
    } else {
      ImGui::TextWrapped("Node %d | %zu voxels%s", id, ttkModel_ ? selectionMembers_.size() : node.members.size(),
                         ttkModel_ ? " (grouped)" : "");
      if (field_ == 2 && ImGui::IsItemHovered() && !node.members.empty())
        ImGui::SetTooltip("Local contrast: %.2f HU\nOriginal HU: %.2f", node.position.y, organ_.density.at(node.members.front()));
    }
    if (!trilinear_ && !navigationMessage_.empty()) {
      ImGui::TextColored({1.f, .78f, .35f, 1}, "Trunk: context only (?)");
      if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s", navigationMessage_.c_str());
      ImGui::SameLine();
      if (ImGui::SmallButton("Select trunk explicitly")) {
        trunkSelectable_ = true;
        select(selected_);
        trunkSelectable_ = false;
      }
    }
    if (ImGui::SmallButton("Clear selection")) select(-1);
    ImGui::SameLine();
    if (ImGui::SmallButton("Branch color...")) ImGui::OpenPopup("Branch color");
    if (selectedElement() >= 0) branchColorPopup(id);
  }
  endColumn();
  ImGui::SetCursorPos({x0, bottom});
  ImGui::Dummy({0, 0});
}

void MedicalView::branchColorPopup(int id) {
  if (ImGui::BeginPopup("Branch color")) {
    ImGui::TextWrapped("The colour stays on this branch while you select other branches.");
    auto current = nodeTransfers_.find(id);
    if (current == nodeTransfers_.end()) {
      if (ImGui::Button("Assign color")) {
        constexpr glm::vec3 palette[]{{.13f, .78f, 1}, {1, .37f, .24f}, {.75f, .51f, .99f}, {.35f, .9f, .45f},
                                      {1, .8f, .2f}};
        TransferFunction transfer;
        const auto color = palette[nodeTransfers_.size() % 5];
        for (std::size_t i = 0; i < transfer.points.size(); ++i)
          transfer.points[i] = glm::vec4(color, glm::mix(.15f, .45f, float(i) / (transfer.points.size() - 1)));
        nodeTransfers_.emplace(id, transfer);
        applyNodeColors();
      }
    } else {
      auto &points = current->second.points;
      glm::vec3 color(points.front());
      float low = points.front().a, high = points.back().a;
      bool changed = ImGui::ColorEdit3("Color", &color.x);
      changed |= ImGui::SliderFloat("Opacity at low HU", &low, 0.f, 1.f, "%.2f");
      changed |= ImGui::SliderFloat("Opacity at high HU", &high, 0.f, 1.f, "%.2f");
      if (changed) {
        for (std::size_t i = 0; i < points.size(); ++i)
          points[i] = glm::vec4(color, glm::mix(low, high, float(i) / (points.size() - 1)));
        applyNodeColors();
      }
      if (ImGui::Button("Remove color")) {
        nodeTransfers_.erase(current);
        applyNodeColors();
      }
    }
    ImGui::EndPopup();
  }
}

void MedicalView::applyNodeColors() {
  if (nodeTransfers_.empty()) renderSettings_.coloredOnly = false; // Nothing left to show alone.
  updateNodeAppearance(); // The selected branch shows its own colour instead of the yellow highlight.
  if (trilinear_ && branches_ && branchTransfer_ && exploration_) {
    for (auto b : coloredTrilinearBranches_) branchTransfer_->overrides.at(b).reset();
    coloredTrilinearBranches_.clear();
    for (const auto &[id, transfer] : nodeTransfers_) {
      const auto branch = branches_->nodeBranch.at(unsigned(id));
      auto local = transfer;
      local.domain = TransferFunction::Domain{center_, width_};
      branchTransfer_->overrides.at(branch) = local;
      coloredTrilinearBranches_.push_back(branch);
    }
    volumeRenderer_.branchTransfer(*exploration_, *branchTransfer_);
    return;
  }
  plMaterials_.clear();
  for (const auto &[id, transfer] : nodeTransfers_) {
    float peak = 0;
    for (const auto &p : transfer.points) peak = std::max(peak, p.a);
    plMaterials_.emplace(id, glm::vec4(glm::vec3(transfer.points.front()), 2.f * peak));
  }
  uploadPlMaterials();
}

void MedicalView::coloredBranchList(float columnRight) {
  if (nodeTransfers_.empty()) {
    ImGui::TextDisabled("No colored branches: select one and use 'Branch color...'.");
    return;
  }
  ImGui::TextUnformatted("Colored:");
  ImGui::SameLine();
  const float rightEdge = ImGui::GetWindowPos().x - ImGui::GetScrollX() + columnRight;
  const float swatch = ImGui::GetFrameHeight() * .8f;
  int removed = -1;
  bool first = true;
  for (const auto &[id, transfer] : nodeTransfers_) {
    if (!first && ImGui::GetItemRectMax().x + ImGui::GetStyle().ItemSpacing.x + swatch < rightEdge) ImGui::SameLine();
    first = false;
    ImGui::PushID(id);
    const glm::vec3 c(transfer.points.front());
    if (ImGui::ColorButton("##swatch", ImVec4(c.r, c.g, c.b, 1), ImGuiColorEditFlags_NoTooltip, {swatch, swatch})) {
      const auto it = std::find(visibleNodes_.begin(), visibleNodes_.end(), unsigned(id));
      if (it != visibleNodes_.end()) select(int(it - visibleNodes_.begin())); // Go back to that branch.
    }
    if (ImGui::IsItemHovered()) ImGui::SetTooltip("Node %d: click to select, right-click to remove its colour", id);
    if (ImGui::IsItemClicked(ImGuiMouseButton_Right)) removed = id;
    ImGui::PopID();
  }
  if (removed >= 0) {
    nodeTransfers_.erase(removed);
    applyNodeColors();
  }
  ImGui::Checkbox("Only colored branches", &renderSettings_.coloredOnly);
  if (ImGui::IsItemHovered())
    ImGui::SetTooltip("DVR shows only the branches you colored (plus the current selection).");
}

void MedicalView::transferEditor(bool heightDisplay, float &displayCenter,
                                 float &displayWidth) {
  if (!ImGui::BeginPopup("DVR transfer function"))
    return;
  ImGui::Text("%s -> color / extinction (1/mm)",
              heightDisplay ? "Height" : "HU");
  ImGui::TextDisabled("Exploration only, not tissue identification.");
  bool changed = false;
  if (ImGui::Button("Reset")) {
    transfer_ = TransferFunction{};
    changed = true;
  }
  ImGui::SameLine();
  ImGui::BeginDisabled(heightDisplay);
  if (ImGui::Button("Soft tissue")) {
    displayCenter = 40;
    displayWidth = 400;
    transfer_ = TransferFunction{};
    changed = true;
  }
  ImGui::SameLine();
  if (ImGui::Button("Bone")) {
    displayCenter = 500;
    displayWidth = 2000;
    transfer_ = TransferFunction{};
    transfer_.points[1].a = 0;
    transfer_.points[2].a = 0.02f;
    changed = true;
  }
  ImGui::SameLine();
  if (ImGui::Button("Lung")) {
    displayCenter = -600;
    displayWidth = 1500;
    transfer_ = TransferFunction{};
    changed = true;
  }
  ImGui::EndDisabled();
  for (std::size_t i = 0; i < transfer_.points.size(); ++i) {
    ImGui::PushID(static_cast<int>(i));
    ImGui::Text(heightDisplay ? "%.1f mm" : "%.0f HU",
                displayCenter +
                    displayWidth *
                        (float(i) / (transfer_.points.size() - 1) - 0.5f));
    ImGui::SameLine(100);
    ImGui::SetNextItemWidth(180);
    changed |= ImGui::ColorEdit3("Color", &transfer_.points[i].x);
    ImGui::SameLine();
    ImGui::SetNextItemWidth(140);
    changed |= ImGui::SliderFloat("Extinction", &transfer_.points[i].w, 0, 1,
                                  "%.3f");
    ImGui::PopID();
  }
  ImGui::TextDisabled(
      "Window/level moves all knots; CT slice stays grayscale.");
  ImGui::TextDisabled(
      "ROI/band overlays can reveal transparent HU; opacity 0 hides all.");
  if (changed)
    volumeRenderer_.transferFunction(transfer_);
  ImGui::EndPopup();
}

} // namespace topology
