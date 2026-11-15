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
  ImGui::TextUnformatted("ANALYSIS");
  ImGui::SameLine();
  if (ImGui::SmallButton("Analyze...")) showStudy_ = !showStudy_;
  if (!graph_.nodes.empty()) {
    ImGui::SameLine();
    if (ImGui::SmallButton("Explore...")) openExploration_ = true;
  }
  if (openExploration_) {
    ImGui::OpenPopup("Explore topological regions");
    openExploration_ = false;
  }
  explorationEditor();
  const bool unionSelected = regionSelectionActive_ && !selectedRegionIds_.empty();
  if (selected_ >= 0 || selectedBranch_ >= 0 || unionSelected || studyBaselineActive_) {
    ImGui::SameLine();
    if (ImGui::SmallButton("Clear ROI")) select(-1);
    ImGui::SameLine();
    if (ImGui::SmallButton("Selection...")) ImGui::OpenPopup("Selection display");
  }
  if (ImGui::BeginPopup("Selection display")) {
    ImGui::BeginDisabled(selected_ < 0 && selectedBranch_ < 0 && !unionSelected && !studyBaselineActive_);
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
  ImGui::Text("f = %.2f %s | %s", threshold, field_ == 0 ? "HU" : "mm",
              mode_ == 5 ? "native trilinear" : mode_ == 4 ? "tetrahedral PL" : "6-neighbor");
  if (!branches_ && mode_ != 5) {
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
  } else if (regionSelectionActive_) {
    ImGui::Text("Region union: %zu elements | %zu unique samples",
                selectedRegionIds_.size(), selectedRegionSamples_);
  } else if (selectedBranch_ >= 0) {
    ImGui::Text("Branch %d | persistence %.2f", selectedBranch_,
                branches_->branches[selectedBranch_].persistence);
  } else if (selected_ >= 0) {
    const auto &node = visible_.nodes[selected_];
    ImGui::Text("ROI %d: %zu voxels | [%.2f, %.2f]", selected_,
                node.members.size(), node.lower, node.upper);
  }
}

void MedicalView::displayControls(float range) {
  const auto sameLineIfFits = [](const char *label) {
    const auto &style = ImGui::GetStyle();
    const float end = ImGui::GetCursorScreenPos().x + ImGui::GetContentRegionAvail().x;
    const float next = ImGui::GetItemRectMax().x + style.ItemSpacing.x;
    if (next + ImGui::CalcTextSize(label).x + 2 * style.FramePadding.x <= end)
      ImGui::SameLine();
  };
  ImGui::TextUnformatted("DISPLAY");
  ImGui::SameLine();
  ImGui::Checkbox("Show graph", &showGraph_);
  if (showGraph_ && (mode_ != 5 || trilinear_)) {
    ImGui::SameLine();
    if (ImGui::Checkbox("3D graph", &graph3D_) && graph3D_ && graphPositions_.empty())
      graphPositions_ = graphLayout3D(visible_, organ_.minimum, organ_.maximum);
    ImGui::SameLine();
    if (ImGui::SmallButton("Reset view")) {
      graphCamera_ = Camera{};
      graphCamera_.distance = 5.3f;
      graphView_ = {};
    }
    if (!graph3D_ && selected_ >= 0) {
      ImGui::SameLine();
      if (ImGui::SmallButton("Focus ROI"))
        graphView_.focus(visible_.nodes[selected_].position, organ_.minimum, organ_.maximum);
    }
  }
  ImGui::SetNextItemWidth(125);
  const bool plDisplay = (segmentation_ || trilinear_) && topologyRendering_ && !studyBaselineActive_;
  float &displayWidth = plDisplay ? topologyWidth_ : width_;
  float &displayCenter = plDisplay ? topologyCenter_ : center_;
  const bool heightDisplay = plDisplay && field_ == 1;
  ImGui::SliderFloat("Window", &displayWidth, 1, heightDisplay ? range : 2500,
                     heightDisplay ? "%.1f mm" : "%.0f HU");
  ImGui::SameLine();
  ImGui::SetNextItemWidth(125);
  ImGui::SliderFloat("Level", &displayCenter,
                     heightDisplay ? organ_.minimum : -1000,
                     heightDisplay ? organ_.maximum : 1500,
                     heightDisplay ? "%.1f mm" : "%.0f HU");
  ImGui::SetNextItemWidth(125);
  ImGui::SliderFloat("Opacity", &opacity_, 0, 1, "%.2f");
  ImGui::SameLine();
  ImGui::SetNextItemWidth(125);
  ImGui::SliderInt("Slice (k)", &slice_, 0, organ_.dimensions.z - 1);
  if (!organ_.contextMask.empty()) {
    ImGui::Checkbox("Liver context (teal)", &showLiverContext_);
    ImGui::SameLine();
    ImGui::SetNextItemWidth(125);
    ImGui::SliderFloat("Liver extinction (1/mm)", &liverContextExtinction_, 0, .05f, "%.3f");
    ImGui::TextDisabled("Tumor: orange | Graph and picking: tumor only");
  }
  if (ImGui::Button("Transfer function..."))
    ImGui::OpenPopup("DVR transfer function");
  if (branches_) {
    sameLineIfFits("Branches...");
    if (ImGui::Button("Branches..."))
      showBranches_ = !showBranches_;
  }
  transferEditor(heightDisplay, displayCenter, displayWidth);
  sameLineIfFits("DVR quality...");
  if (ImGui::Button("DVR quality..."))
    ImGui::OpenPopup("DVR quality");
  qualityEditor();
  sameLineIfFits("Hybrid...");
  if (ImGui::Button("Hybrid...")) ImGui::OpenPopup("Hybrid surfaces and volume");
  hybridEditor();
  sameLineIfFits("Guides...");
  if (ImGui::Button("Guides...")) ImGui::OpenPopup("Dataset guides");
  ImGui::SetNextWindowSize({std::min(430.f, ImGui::GetIO().DisplaySize.x - 32), 0}, ImGuiCond_Appearing);
  ImGui::SetNextWindowSizeConstraints({0, 0}, {460, ImGui::GetIO().DisplaySize.y - 32});
  if (ImGui::BeginPopup("Dataset guides")) {
    ImGui::Checkbox("Show dataset segmentations", &segmentationGuide_.enabled);
    ImGui::TextWrapped("Visual reference only: HU, analysis domain and topology stay unchanged.");
    ImGui::BeginDisabled(!segmentationGuide_.enabled);
    ImGui::Checkbox("CT slice", &segmentationGuide_.slice);
    ImGui::SameLine();
    ImGui::Checkbox("Volume", &segmentationGuide_.volume);
    ImGui::SliderFloat("Guide opacity", &segmentationGuide_.opacity, 0, 1, "%.2f");
    if (source_) for (int label : source_->organs) {
      ImGui::PushID(label);
      ImGui::Checkbox(organName(*source_, label), &segmentationGuide_.visible[label]);
      ImGui::SameLine();
      ImGui::ColorEdit3("Color", &segmentationGuide_.colors[label].x, ImGuiColorEditFlags_NoInputs);
      ImGui::PopID();
    }
    ImGui::EndDisabled();
    ImGui::TextWrapped("Colors are dataset annotations, not topological regions. Deep labels may be occluded in the volume; use the CT slice as reference.");
    ImGui::Separator();
    ImGui::TextWrapped("Ctrl + click a visible label on the CT slice: mark its connected area in this slice and the related nodes/branches in blue. Other disconnected areas with the same label are not included.");
    if (!labelLinkStatus_.empty()) ImGui::TextWrapped("%s", labelLinkStatus_.c_str());
    ImGui::TextWrapped("Shift + left-drag on CT slice: mark nodes and branches containing native samples in the rectangle. Blue nodes/lines mark matches; other branches stay visible.");
    ImGui::TextWrapped("Grouped branches mark their visible ancestor. This is sample intersection, not an anatomical segmentation or continuous overlap test.");
    ImGui::TextWrapped("Use ANALYSIS > Explore... to select linked elements and navigate their connections in any graph mode.");
    if (sliceRegion_) {
      ImGui::Text("Slice k=%d | %u visible %s", sliceRegion_->low.z, regionMatched_, branches_ ? "branches" : "nodes");
      if (!regionMatched_) ImGui::TextWrapped("No visible match. Check drawing filters or show all branches.");
      if (labelSlice_) ImGui::Text("Label %u | %u native samples", unsigned(labelSlice_->label), labelSlice_->samples);
      if (ImGui::Button("Clear slice region")) {
        sliceRegion_.reset(); labelSlice_.reset(); labelLinkStatus_.clear(); linkSliceRegion();
      }
    }
    ImGui::EndPopup();
  }
  sameLineIfFits("Method...");
  if (ImGui::Button("Method...")) ImGui::OpenPopup("Medical method");
  ImGui::SetNextWindowSizeConstraints({0, 0}, {std::min(460.f, ImGui::GetIO().DisplaySize.x - 32),
                                             ImGui::GetIO().DisplaySize.y - 32});
  if (ImGui::BeginPopup("Medical method")) {
    ImGui::PushTextWrapPos(ImGui::GetCursorPosX() + 390);
    const char *methods[]{
        "Mapper groups connected samples in overlapping scalar intervals. Coverage settings affect the result.",
        "Merge tree tracks sublevel components using 6-neighbor connectivity.",
        "Split tree tracks superlevel components using 6-neighbor connectivity.",
        "Reeb preview uses finite-band adjacency; it is not an exact Reeb graph.",
        "PL contour tree uses a tetrahedral interpolant. Branch selection is topological, not an anatomical label.",
        "Trilinear contour tree uses the native cell interpolant. Branch selection is topological, not an anatomical label."};
    ImGui::TextWrapped("%s", methods[mode_]);
    ImGui::Spacing();
    ImGui::TextWrapped("Research prototype. Not validated for diagnosis or surgical planning.");
    ImGui::PopTextWrapPos();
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

void MedicalView::qualityEditor() {
  if (!ImGui::BeginPopup("DVR quality"))
    return;
  ImGui::BeginDisabled(field_ != 0);
  if (ImGui::Button("Anatomical soft tissue"))
    anatomicalAppearance();
  ImGui::EndDisabled();
  ImGui::SameLine();
  if (ImGui::Button("Basic lighting"))
    renderSettings_ = VolumeRenderSettings{}.withSelectionFrom(renderSettings_);
  ImGui::SameLine();
  if (ImGui::Button("Detailed lighting (slower)"))
    renderSettings_ = VolumeRenderSettings::detailed().withSelectionFrom(renderSettings_);
  ImGui::TextDisabled("Illustrative appearance, not tissue identification.");
  ImGui::Checkbox("Interactive quality", &renderSettings_.adaptiveQuality);
  ImGui::TextDisabled(
      "During interaction: coarser rays, no shadows/AO; restored on release.");
  ImGui::Checkbox("Gradient lighting", &renderSettings_.shading);
  ImGui::BeginDisabled(!renderSettings_.shading);
  ImGui::Checkbox("Smooth lighting normals", &renderSettings_.smoothNormals);
  if (renderSettings_.smoothNormals)
    ImGui::SliderFloat("Normal radius", &renderSettings_.normalRadiusMm,
                       0.25f, 5.f, "%.2f mm");
  if (renderSettings_.smoothNormals)
    ImGui::TextDisabled("Filtered organ normals only; CT detail stays native.");
  ImGui::Checkbox("Local volumetric shadows (slower)", &renderSettings_.shadows);
  if (renderSettings_.shadows) {
    ImGui::SliderFloat("Shadow reach", &renderSettings_.shadowDistanceMm, 1,
                       100, "%.0f mm");
    ImGui::SliderFloat("Shadow strength", &renderSettings_.shadowStrength, 0, 1);
  }
  ImGui::SliderFloat("Ambient fill", &renderSettings_.ambient, 0.1f, 1);
  ImGui::Checkbox("Ambient occlusion (slower)", &renderSettings_.ambientOcclusion);
  if (renderSettings_.ambientOcclusion) {
    ImGui::SliderFloat("AO reach", &renderSettings_.aoDistanceMm, 0.5f, 20.f,
                       "%.1f mm");
    ImGui::SliderFloat("AO strength", &renderSettings_.aoStrength, 0, 1);
  }
  ImGui::EndDisabled();
  ImGui::Checkbox("Linear-light compositing", &renderSettings_.linearCompositing);
  ImGui::Checkbox("Ray jitter", &renderSettings_.jitter);
  ImGui::Checkbox("Smooth organ boundary", &renderSettings_.smoothMask);
  if (branches_ && renderSettings_.smoothMask)
    ImGui::TextWrapped(
        "PL boundary opacity fades inward, without changing branch ownership. "
        "Disable to inspect thin regions with the original cube boundary.");
  bool fine = renderSettings_.stepVoxels < 0.5f;
  if (ImGui::Checkbox("Fine sampling (slower)", &fine))
    renderSettings_.stepVoxels = fine ? 0.25f : 0.5f;
  ImGui::TextDisabled(
      "Display only; native CT, topology and ROI stay unchanged.");
  ImGui::TextDisabled("Jitter reduces coherent bands but may add fine grain.");
  ImGui::TextDisabled("Shadows are approximate; compare with unlit CT views.");
  ImGui::EndPopup();
}
} // namespace topology
