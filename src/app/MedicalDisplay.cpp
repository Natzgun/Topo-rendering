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
  ImGui::BeginDisabled(selected_ < 0 && selectedBranch_ < 0);
  if (ImGui::SmallButton("Clear ROI"))
    select(-1);
  ImGui::SameLine();
  if (ImGui::SmallButton("Selection..."))
    ImGui::OpenPopup("Selection display");
  ImGui::EndDisabled();
  if (ImGui::BeginPopup("Selection display")) {
    ImGui::BeginDisabled(selected_ < 0 && selectedBranch_ < 0);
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
  ImGui::SetNextItemWidth(110);
  ImGui::BeginDisabled(bool(branches_) || mode_ == 5);
  if (ImGui::SliderInt("Display min. voxels", &minimumSize_, 0, 512))
    filterGraph();
  if (minimumSize_ > 0 && !branches_ && mode_ != 5)
    ImGui::TextWrapped("Filtered drawing: deleting nodes/edges can break paths and hide cycles. Set 0 for the full graph.");
  ImGui::EndDisabled();
  ImGui::SameLine();
  ImGui::Text("%zu / %zu nodes", visible_.nodes.size(), graph_.nodes.size());
  if (selectedBranch_ >= 0) {
    ImGui::Text("Branch %d | persistence %.2f", selectedBranch_,
                branches_->branches[selectedBranch_].persistence);
  } else if (selected_ >= 0) {
    const auto &node = visible_.nodes[selected_];
    ImGui::Text("ROI %d: %zu voxels | [%.2f, %.2f]", selected_,
                node.members.size(), node.lower, node.upper);
  } else
    ImGui::TextDisabled(mode_ == 5 && !trilinear_
        ? "CT preview: compute a tree to select branches."
        : "Click a node to inspect its CT region.");
}

void MedicalView::displayControls(float range) {
  ImGui::TextUnformatted("DISPLAY");
  ImGui::SameLine();
  if (ImGui::Checkbox("3D graph", &graph3D_) && graph3D_ &&
      graphPositions_.empty())
    graphPositions_ = graphLayout3D(visible_, organ_.minimum, organ_.maximum);
  ImGui::SameLine();
  if (ImGui::SmallButton("Reset view")) {
    graphCamera_ = Camera{};
    graphCamera_.distance = 5.3f;
    graphView_ = {};
  }
  ImGui::SameLine();
  ImGui::BeginDisabled(graph3D_ || selected_ < 0);
  if (ImGui::SmallButton("Focus ROI"))
    graphView_.focus(visible_.nodes[selected_].position, organ_.minimum,
                     organ_.maximum);
  ImGui::EndDisabled();
  ImGui::SetNextItemWidth(125);
  const bool plDisplay = (segmentation_ || trilinear_) && topologyRendering_;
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
    ImGui::SameLine();
    if (ImGui::Button("Branches..."))
      showBranches_ = !showBranches_;
  }
  transferEditor(heightDisplay, displayCenter, displayWidth);
  ImGui::SameLine();
  if (ImGui::Button("DVR quality..."))
    ImGui::OpenPopup("DVR quality");
  qualityEditor();
  if (ImGui::CollapsingHeader("Method / limitations")) {
    ImGui::TextWrapped("All methods analyze the rectangular box, including surrounding tissues. "
                      "Organ labels locate the box; they do not restrict graph membership.");
    ImGui::TextWrapped(
        "Mapper: overlapping scalar intervals. Merge/split: discrete component "
        "forests; equal values processed together. Node ROI selects its branch "
        "region. Display filtering hides nodes, never changes computation.");
    ImGui::TextWrapped(
        "Contour tree: join/split combination on tetrahedralized voxel cubes. "
        "HU at shared corners averages incident organ samples; height uses "
        "physical coordinates. Symbolic ties are collapsed. Domains with "
        "tunnels are rejected. Node ROI is the union of incident arc voxels, "
        "not an anatomical label.");
    ImGui::TextWrapped(
        "Reeb preview is finite-band adjacency, not exact Reeb extraction. The "
        "slice uses native index axes, not anatomical reformatting.");
    ImGui::TextWrapped(
        "Research prototype, not validated for diagnosis or surgical planning. "
        "Rendering cannot recover details absent from the CT acquisition.");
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
