#include "topology/app/MedicalView.hpp"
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
    for (const auto i : graph_.nodes.at(id).members) groups.at(i) = static_cast<unsigned>(rows.size());
  }
  volumeRenderer_.discreteMaterials(groups, rows);
}
void MedicalView::displayControls() {
  ImGui::SetNextItemWidth(145);
  const int firstSlice = organ_.offset.z;
  int sourceSlice = firstSlice + slice_;
  if (ImGui::SliderInt("Axial slice", &sourceSlice, firstSlice, firstSlice + organ_.dimensions.z - 1))
    slice_ = sourceSlice - firstSlice;
  ImGui::SameLine();
  ImGui::SetNextItemWidth(112);
  ImGui::SliderFloat("Window", &width_, 1, 2500, "%.0f HU");
  ImGui::SameLine();
  ImGui::SetNextItemWidth(112);
  ImGui::SliderFloat("Level", &center_, -1000, 1500, "%.0f HU");
  ImGui::BeginDisabled(!source_ || source_->organs.empty());
  ImGui::Checkbox("Reference annotations", &segmentationGuide_.enabled);
  ImGui::EndDisabled();

  const int id = selectedElement();
  if (id < 0 && comparisonDvr_ == 0) return;
  ImGui::SetNextItemWidth(180);
  int view = renderSettings_.contextOpacity == 0 ? 2 : renderSettings_.revealFocus && renderSettings_.contextOpacity == 1 ? 3
             : renderSettings_.contextOpacity < 1 ? 1 : 0;
  if (ImGui::Combo("DVR context", &view, "Original context\0Attenuate context\0Isolate selection\0Reveal focus by ray\0")) {
    renderSettings_.contextOpacity = view == 2 ? 0.f : view == 1 ? .15f : 1.f;
    renderSettings_.revealFocus = view == 3;
  }
  if (id < 0) return;
  const auto &node = visible_.nodes.at(selected_);
  if (trilinear_) {
    ImGui::Text("Node %d | %.1f HU | Highlights its contour support", id, node.position.y);
  } else if (node.interval == GraphNode::superarcRegionInterval) {
    ImGui::Text("Node %d | TTK superarc region | %zu voxels", id, node.members.size());
    if (field_ == 2 && ImGui::IsItemHovered() && !node.members.empty())
      ImGui::SetTooltip("Local contrast range: [%.2f, %.2f] HU\nOriginal HU at first member: %.2f",
                        node.lower, node.upper, organ_.density.at(node.members.front()));
  } else {
    ImGui::Text("Node %d | %zu voxels", id, node.members.size());
    if (field_ == 2 && ImGui::IsItemHovered() && !node.members.empty())
      ImGui::SetTooltip("Local contrast: %.2f HU\nOriginal HU: %.2f", node.position.y, organ_.density.at(node.members.front()));
  }
  ImGui::SameLine();
  if (ImGui::SmallButton("Clear selection")) select(-1);
  ImGui::SameLine();
  if (ImGui::SmallButton("Local transfer function..."))
    ImGui::OpenPopup("Selected node transfer");
  if (mode_ >= 1 && mode_ <= 3 && node.interval == GraphNode::superarcRegionInterval && !node.members.empty()) {
    ImGui::SameLine();
    if (ImGui::SmallButton("Persistent region material...")) ImGui::OpenPopup("PL region material");
  }
  if (ImGui::BeginPopup("PL region material")) {
    ImGui::TextWrapped("This superarc keeps its material when you select another region.");
    auto current = plMaterials_.find(id);
    if (current == plMaterials_.end()) {
      if (ImGui::Button("Assign material")) {
        constexpr glm::vec4 palette[]{{.13f,.78f,1,.45f}, {1,.37f,.24f,.45f}, {.75f,.51f,.99f,.45f}};
        plMaterials_.emplace(id, palette[plMaterials_.size() % 3]);
        uploadPlMaterials();
      }
    } else {
      bool changed = ImGui::ColorEdit3("Color", &current->second.x);
      changed |= ImGui::SliderFloat("Peak extinction (1/mm)", &current->second.w, 0.f, 2.f);
      if (ImGui::Button("Remove material")) { plMaterials_.erase(current); changed = true; }
      if (changed) uploadPlMaterials();
    }
    ImGui::EndPopup();
  }
  if (ImGui::BeginPopup("Selected node transfer")) {
    auto current = nodeTransfers_.find(id);
    if (current == nodeTransfers_.end()) {
      if (ImGui::Button("Customize")) {
        TransferFunction transfer;
        for (auto &point : transfer.points) point = {1.f, .86f, .10f, .25f};
        nodeTransfers_.emplace(id, transfer);
        updateNodeAppearance();
      }
    } else {
      auto &points = current->second.points;
      glm::vec3 color(points.front());
      float low = points.front().a, high = points.back().a;
      bool changed = ImGui::ColorEdit3("Color", &color.x);
      changed |= ImGui::SliderFloat("Low HU extinction", &low, 0.f, 1.f, "%.2f");
      changed |= ImGui::SliderFloat("High HU extinction", &high, 0.f, 1.f, "%.2f");
      if (changed) {
        for (std::size_t i = 0; i < points.size(); ++i)
          points[i] = glm::vec4(color, glm::mix(low, high, float(i) / (points.size() - 1)));
        updateNodeAppearance();
      }
      if (ImGui::Button("Restore yellow highlight")) {
        nodeTransfers_.erase(current);
        updateNodeAppearance();
      }
    }
    ImGui::EndPopup();
  }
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
