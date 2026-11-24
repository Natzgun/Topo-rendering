#include "topology/app/MedicalView.hpp"
#include "topology/topology/GraphLayout.hpp"
#include <imgui.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>

namespace topology {
namespace {
constexpr auto flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove |
                       ImGuiWindowFlags_NoSavedSettings;
void panel(const char *name, ImVec2 position, ImVec2 size) {
  ImGui::SetNextWindowPos(position);
  ImGui::SetNextWindowSize(size);
  ImGui::Begin(name, nullptr, flags);
}
} // namespace
MedicalView::MedicalView(std::string directory, int organ, int field, int mode,
                         int selected, bool fullCT, float roiMarginMm, bool includeRelatedLabels,
                         bool autoAnalyze, bool autoContinuousMeasures, int caseNumber)
    : directory_(std::move(directory)), fullCT_(fullCT), roiMarginMm_(roiMarginMm),
      includeRelatedLabels_(includeRelatedLabels), autoContinuousMeasures_(autoContinuousMeasures),
      label_(organ), field_(field),
      mode_(mode), initialSelection_(selected) {
  if (mode < 0 || mode > 5 || mode == 4)
    throw std::invalid_argument("Unsupported medical topology mode");
  caseNumber_ = caseNumber;
  caseInput_ = caseNumber >= 0 ? caseNumber : 8;
  camera_.distance = 5.0f;
  if (field_ == 0)
    anatomicalAppearance();
  renderSettings_.contextOpacity = .12f;
  renderSettings_.nodeHighlight = true;
  renderSettings_.revealFocus = true;
  request(false, !(autoAnalyze || selected >= 0));
}
MedicalView::~MedicalView() {
  if (buildState_) buildState_->cancel = true;
}
void MedicalView::filterGraph() {
  visible_ = {};
  visibleNodes_.clear();
  visibleBranches_.clear();
  std::vector<int> map(graph_.nodes.size(), -1);
  for (unsigned i = 0; i < graph_.nodes.size(); ++i) {
    if (mode_ == 0 && graph_.nodes[i].members.size() < static_cast<unsigned>(minimumSize_))
      continue;
    map[i] = static_cast<int>(visible_.nodes.size());
    visible_.nodes.push_back(graph_.nodes[i]);
    visibleNodes_.push_back(i);
  }
  for (unsigned i = 0; i < graph_.edges.size(); ++i) {
    const auto &edge = graph_.edges[i];
    if (map[edge.from] >= 0 && map[edge.to] >= 0) {
      visible_.edges.push_back({static_cast<unsigned>(map[edge.from]),
                                static_cast<unsigned>(map[edge.to]),
                                edge.path});
    }
  }
  if (!regionSelectionActive_ && !studyBaselineActive_ && !pointFocus_) select(-1);
  updateRegionHighlights();
}
void MedicalView::linkSliceRegion() {
  regionOwners_.assign(branches_ ? branches_->branches.size() : graph_.nodes.size(), 0);
  if (!sliceRegion_) { updateRegionHighlights(); return; }
  if (branches_) {
    regionOwners_ = sliceRegionMatches(*sliceRegion_, branches_->branches.size(),
        [&](glm::ivec3 p) -> std::optional<unsigned> {
          if (labelSlice_ && !labelSlice_->contains(p)) return std::nullopt;
          const auto id = organ_.index(p);
          return exploration_->nativeBranch.at(id);
        });
  } else {
    for (unsigned n = 0; n < graph_.nodes.size(); ++n)
      for (auto id : graph_.nodes[n].members)
        if (labelSlice_ ? labelSlice_->contains(organ_.coordinates(id)) :
                         sliceRegion_->contains(organ_.coordinates(id))) {
          regionOwners_[n] = 1; break;
        }
  }
  updateRegionHighlights();
}
void MedicalView::linkGuidedSlice(glm::ivec2 seed) {
  if (!segmentationGuide_.enabled || !segmentationGuide_.slice || segmentationGuide_.opacity <= 0) {
    labelLinkStatus_ = "Enable Guides > Show dataset segmentations > CT slice first.";
    return;
  }
  if (!source_ || source_->labels.empty()) {
    labelLinkStatus_ = "This dataset has no segmentation labels.";
    return;
  }
  const auto labelAt = [&](glm::ivec3 p) {
    p += organ_.offset;
    return source_->labels.at((std::size_t(p.z)*source_->dimensions.y + p.y)*source_->dimensions.x + p.x);
  };
  const unsigned label = labelAt(glm::ivec3(seed, slice_));
  if (!label || label >= segmentationGuide_.visible.size() || !segmentationGuide_.visible[label]) {
    labelLinkStatus_ = "No visible dataset label at that point; previous link kept.";
    return;
  }
  labelSlice_ = sliceLabelComponent(glm::ivec2(organ_.dimensions), slice_, seed, labelAt);
  setStudySeed(glm::ivec3(seed, slice_));
  sliceRegion_ = labelSlice_->bounds;
  sliceRegionDragging_ = false;
  labelLinkStatus_.clear();
  linkSliceRegion();
  if (regionalWorkflow_) openExploration_ = true;
}
void MedicalView::updateRegionHighlights() {
  regionNodeHighlights_.assign(visible_.nodes.size(), 0);
  regionEdgeHighlights_.assign(visible_.edges.size(), 0);
  regionMatched_ = 0;
  regionMatches_.clear();
  if (regionOwners_.empty()) { updateSelectionHighlights(); return; }
  if (branches_) {
    std::vector<uint8_t> representatives(branches_->branches.size(), 0);
    for (unsigned b = 0; b < regionOwners_.size(); ++b)
      if (regionOwners_[b]) representatives.at(branchTransfer_->representative[b]) = 1;
    for (unsigned b = 0; b < representatives.size(); ++b)
      if (representatives[b]) regionMatches_.push_back(b);
    for (unsigned e = 0; e < visibleBranches_.size(); ++e)
      if (representatives[visibleBranches_[e]]) {
        regionEdgeHighlights_[e] = 1;
        regionNodeHighlights_[visible_.edges[e].from] = 1;
        regionNodeHighlights_[visible_.edges[e].to] = 1;
      }
    for (unsigned n = 0; n < visibleNodes_.size(); ++n)
      if (representatives[branchTransfer_->representative[branches_->nodeBranch[visibleNodes_[n]]]])
        regionNodeHighlights_[n] = 1;
  } else {
    for (unsigned n = 0; n < visibleNodes_.size(); ++n) {
      regionNodeHighlights_[n] = regionOwners_[visibleNodes_[n]];
      if (regionNodeHighlights_[n]) regionMatches_.push_back(visibleNodes_[n]);
    }
  }
  regionMatched_ = static_cast<unsigned>(regionMatches_.size());
  updateSelectionHighlights();
}
void MedicalView::linkSlicePoint(glm::ivec2 sample) {
  setStudySeed(glm::ivec3(sample, slice_));
  labelSlice_.reset();
  labelLinkStatus_.clear();
  sliceRegion_ = SliceRegion{glm::ivec3(sample, slice_), glm::ivec3(sample, slice_)};
  linkSliceRegion();
  // Overlapping Mapper cover elements (and terminal tree plateaus) need not
  // have a unique owner. Present every visible match instead of guessing one.
  if (!regionalWorkflow_) {
    select(-1);
    if (regionMatches_.size() == 1) selectExplorationElement(regionMatches_.front());
  }
  openExploration_ = true;
}
void MedicalView::select(int node) {
  selected_ = node;
  selectedBranch_ = -1;
  volumeRenderer_.selectBranch(-1);
  const auto *members = node >= 0 && !trilinear_ ? &visible_.nodes.at(node).members : nullptr;
  if (!trilinear_) volumeRenderer_.select(organ_, members);
  updateNodeAppearance();
  if (node < 0) return;

  std::vector<unsigned> perSlice(organ_.dimensions.z, 0);
  const auto slab = unsigned(organ_.dimensions.x) * unsigned(organ_.dimensions.y);
  if (trilinear_) {
    // The clicked critical node remains the selection. Its owning branch
    // supplies the spatial support for the continuous renderer.
    const auto id = visibleNodes_.at(node);
    selectedBranch_ = static_cast<int>(branches_->nodeBranch.at(id));
    volumeRenderer_.selectBranch(selectedBranch_);
    std::vector<unsigned> criticalPerSlice(perSlice.size(), 0);
    for (std::size_t i = 0; i < exploration_->nativeBranch.size(); ++i) {
      if (exploration_->nativeBranch[i] != unsigned(selectedBranch_)) continue;
      ++perSlice[i / slab];
      const auto region = trilinear_->vertexRegions[i];
      if (region.kind == ContourRegion::Kind::Node && region.index == id)
        ++criticalPerSlice[i / slab];
    }
    if (std::any_of(criticalPerSlice.begin(), criticalPerSlice.end(), [](unsigned n) { return n != 0; }))
      perSlice = std::move(criticalPerSlice);
  } else {
    for (auto member : *members) ++perSlice[member / slab];
  }
  const auto mostSamples = std::max_element(perSlice.begin(), perSlice.end());
  if (*mostSamples) slice_ = static_cast<int>(mostSamples - perSlice.begin());
}

void MedicalView::updateNodeAppearance() {
  const auto appearance = nodeTransfers_.find(selectedElement());
  volumeRenderer_.nodeTransfer(appearance == nodeTransfers_.end() ? nullptr : &appearance->second);
}

bool MedicalView::frame(int fw, int fh) {
  const auto &io = ImGui::GetIO();
  capturesEscape_ = io.WantCaptureKeyboard ||
      ImGui::IsPopupOpen(nullptr, ImGuiPopupFlags_AnyPopupId | ImGuiPopupFlags_AnyPopupLevel);
  receiveContinuousMeasures();
  receiveResult();

  const auto size = io.DisplaySize;
  const bool busy = pending_.valid();
  panel("CT header", {12, 12}, {size.x - 24, 150});
  const bool back = ImGui::Button("Teaching surfaces");
  ImGui::SameLine();
  if (ImGui::Button("Load CT case...")) ImGui::OpenPopup("Medical cases");
  if (caseNumber_ >= 0) {
    ImGui::SameLine();
    ImGui::Text("Case %d", caseNumber_);
  }
  studyCaseEditor();

  ImGui::BeginDisabled(busy);
  constexpr const char *algorithms[]{"Contour tree (trilinear)", "Merge tree (TTK)",
      "Split tree (TTK)", "Reeb graph (TTK)"};
  ImGui::SetNextItemWidth(245);
  if (ImGui::BeginCombo("Algorithm", mode_ == 0 ? "Mapper" : algorithms[mode_ == 5 ? 0 : mode_])) {
    for (int i = 0; i < 4; ++i) {
      const int mode = i == 0 ? 5 : i;
      if (ImGui::Selectable(algorithms[i], mode_ == mode) && mode_ != mode) {
        mode_ = mode;
        request(false, true);
      }
    }
    ImGui::EndCombo();
  }
  ImGui::SameLine();
  if (ImGui::Button("Compute graph")) {
    if (mode_ == 5 && loaded_ && analysisSource_) requestTree(false);
    else request(false, false);
  }
  ImGui::SameLine();
  ImGui::BeginDisabled(!source_);
  if (ImGui::Button("Analysis box...")) {
    // Initialise draft state from current mode.
    if (fullCT_)
      draftRoiMode_ = 1;
    else if (customBox_)
      draftRoiMode_ = 2;
    else
      draftRoiMode_ = 0;
    draftLabel_ = label_;
    draftBounds_ = loaded_ ? VolumeBox{organ_.offset, organ_.offset + organ_.dimensions}
                           : VolumeBox{{0, 0, 0}, source_->dimensions};
    ImGui::OpenPopup("Analysis domain");
  }
  if (ImGui::BeginPopup("Analysis domain")) {
    ImGui::TextUnformatted("ROI mode");
    ImGui::RadioButton("Organ / segmentation", &draftRoiMode_, 0);
    ImGui::SameLine();
    ImGui::RadioButton("Full CT", &draftRoiMode_, 1);
    ImGui::SameLine();
    ImGui::RadioButton("Manual box", &draftRoiMode_, 2);
    ImGui::Separator();

    bool valid = true;
    if (draftRoiMode_ == 0) {
      // ── Organ / segmentation ROI ─────────────────────────────────────────
      if (source_->organs.empty()) {
        ImGui::TextWrapped("No segmentation labels found in this case. "
                           "Load a case that includes a label file, or choose "
                           "Full CT / Manual box.");
        valid = false;
      } else {
        // Build a human-readable combo from the labels present in this CT.
        const auto &organs = source_->organs;
        ImGui::SetNextItemWidth(200);
        if (ImGui::BeginCombo("Segmentation label",
                              organName(*source_, draftLabel_))) {
          for (int i = 0; i < static_cast<int>(organs.size()); ++i) {
            const int lbl = organs[i];
            char entry[64];
            std::snprintf(entry, sizeof(entry), "%s (label %d)",
                          organName(*source_, lbl), lbl);
            if (ImGui::Selectable(entry, lbl == draftLabel_))
              draftLabel_ = lbl;
          }
          ImGui::EndCombo();
        }
        ImGui::SliderFloat("Margin (mm)", &roiMarginMm_, 0.f, 60.f, "%.0f mm");
        ImGui::Checkbox("Include related labels (liver + tumour)",
                        &includeRelatedLabels_);
        ImGui::TextWrapped("The ROI box will be derived automatically from the "
                           "voxels annotated as \"%s\".",
                           organName(*source_, draftLabel_));
      }
    } else if (draftRoiMode_ == 1) {
      // ── Full CT ──────────────────────────────────────────────────────────
      ImGui::TextWrapped("The entire CT volume will be used as the analysis domain.");
    } else {
      // ── Manual box ───────────────────────────────────────────────────────
      ImGui::InputInt3("First voxel (x, y, z)", &draftBounds_.low.x);
      ImGui::InputInt3("End, exclusive (x, y, z)", &draftBounds_.high.x);
      for (int axis = 0; axis < 3; ++axis)
        valid &= draftBounds_.low[axis] >= 0 &&
                 draftBounds_.high[axis] <= source_->dimensions[axis] &&
                 draftBounds_.low[axis] <= draftBounds_.high[axis] - 2LL;
      ImGui::Text("CT size: %d x %d x %d", source_->dimensions.x,
                  source_->dimensions.y, source_->dimensions.z);
      ImGui::TextUnformatted("Use at least two voxels per axis.");
    }

    ImGui::Separator();
    ImGui::BeginDisabled(!valid);
    if (ImGui::Button("Apply")) {
      fullCT_    = (draftRoiMode_ == 1);
      customBox_ = (draftRoiMode_ == 2);
      if (draftRoiMode_ == 0) label_ = draftLabel_;
      if (draftRoiMode_ == 2) customBounds_ = draftBounds_;
      request(false, false);
      ImGui::CloseCurrentPopup();
    }
    ImGui::EndDisabled();
    ImGui::SameLine();
    if (ImGui::Button("Cancel")) ImGui::CloseCurrentPopup();
    ImGui::EndPopup();
  }
  ImGui::EndDisabled();
  ImGui::EndDisabled();

  if (busy) {
    ImGui::TextUnformatted(treePending_ || mode_ != 5 ? "Computing graph..." : "Loading CT...");
    if (treePending_ && buildState_) {
      const auto complete = buildState_->completed.load(), total = buildState_->total.load();
      if (total) {
        ImGui::SameLine();
        ImGui::Text("%zu / %zu", complete, total);
      }
      ImGui::SameLine();
      if (ImGui::SmallButton("Cancel")) buildState_->cancel = true;
    }
  } else if (!error_.empty()) {
    ImGui::TextWrapped("%s", error_.c_str());
    if (mode_ == 5 && fullCT_ && loaded_)
      ImGui::TextUnformatted("Use Analysis box to compute the trilinear tree on a smaller region.");
  } else if (loaded_) {
    ImGui::Text("%d x %d x %d voxels | %s", organ_.dimensions.x, organ_.dimensions.y,
        organ_.dimensions.z, graph_.nodes.empty() ? "CT ready" :
        treeCacheHit_ ? "Graph loaded from cache" : "Graph computed");
  }
  ImGui::End();
  if (!loaded_) return back;

  const float leftWidth = (size.x - 36) * 0.52f;
  const float contentHeight = std::max(120.f, size.y - 332);
  const ImVec2 volumePos(12, 174), volumeSize(leftWidth, contentHeight * 0.59f);
  const ImVec2 slicePos(12, volumePos.y + volumeSize.y + 8),
      sliceSize(leftWidth, contentHeight * 0.41f - 8);
  const ImVec2 graphTitlePos(leftWidth + 24, 174);
  const ImVec2 graphPos(leftWidth + 24 + 76, 212);
  const ImVec2 graphSize(std::max(1.f, size.x - graphPos.x - 12), contentHeight - 38);
  const bool hasGraph = !visible_.nodes.empty();
  const auto inside = [&](ImVec2 pos, ImVec2 extent) {
    return io.MousePos.x >= pos.x && io.MousePos.x < pos.x + extent.x &&
           io.MousePos.y >= pos.y && io.MousePos.y < pos.y + extent.y;
  };
  const auto graphExtent = glm::vec2(graphSize.x, graphSize.y);
  if (!io.WantCaptureMouse) {
    if (inside(volumePos, volumeSize)) {
      if (ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
        camera_.yaw -= io.MouseDelta.x * 0.008f;
        camera_.pitch = std::clamp(camera_.pitch + io.MouseDelta.y * 0.008f, -1.4f, 1.4f);
      }
      camera_.distance = std::clamp(camera_.distance - io.MouseWheel * 0.35f, 3.8f, 12.f);
    }
    if (inside(slicePos, sliceSize))
      slice_ = std::clamp(slice_ + static_cast<int>(io.MouseWheel), 0, organ_.dimensions.z - 1);
    if (hasGraph && inside(graphPos, graphSize)) {
      if (ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
        graphDragging_ = true;
        graphMoved_ = false;
      }
      if (io.MouseWheel != 0)
        graphView_.zoomAt(std::exp(io.MouseWheel * .2f),
            {io.MousePos.x - graphPos.x, io.MousePos.y - graphPos.y}, graphExtent);
    }
    if (graphDragging_ && ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
      graphMoved_ = true;
      graphView_.pan({io.MouseDelta.x, io.MouseDelta.y}, graphExtent);
    }
    if (graphDragging_ && !graphMoved_ && inside(graphPos, graphSize) &&
        ImGui::IsMouseReleased(ImGuiMouseButton_Left)) {
      const auto p = graphView_.position({io.MousePos.x - graphPos.x, io.MousePos.y - graphPos.y},
          graphExtent, organ_.minimum, organ_.maximum);
      const auto bounds = graphView_.bounds(organ_.minimum, organ_.maximum);
      const glm::vec2 units((bounds.y - bounds.x) / graphSize.x, (bounds.w - bounds.z) / graphSize.y);
      int closest = -1;
      float distance = 12.f;
      for (unsigned i = 0; i < visible_.nodes.size(); ++i) {
        const float candidate = glm::length((visible_.nodes[i].position - p) / units);
        if (candidate < distance) {
          distance = candidate;
          closest = static_cast<int>(i);
        }
      }
      select(closest);
    }
  }
  if (!ImGui::IsMouseDown(ImGuiMouseButton_Left)) graphDragging_ = false;

  panel("CT controls", {12, size.y - 146}, {size.x - 24, 134});
  ImGui::BeginDisabled(busy);
  displayControls();
  ImGui::EndDisabled();
  ImGui::End();

  const auto viewport = [&](ImVec2 p, ImVec2 extent) {
    const float sx = fw / size.x, sy = fh / size.y;
    return Viewport{int(p.x * sx), int((size.y - p.y - extent.y) * sy),
                    std::max(1, int(extent.x * sx)), std::max(1, int(extent.y * sy))};
  };
  volumeRenderer_.topologyEnabled(bool(trilinear_));
  volumeRenderer_.segmentationGuide(segmentationGuide_);
  if (!io.WantCaptureMouse && (inside(volumePos, volumeSize) || inside(graphPos, graphSize)) &&
      (ImGui::IsMouseDragging(ImGuiMouseButton_Left) || io.MouseWheel != 0))
    volumeInteractionUntil_ = ImGui::GetTime() + .15;
  const auto settings = ImGui::GetTime() < volumeInteractionUntil_
                      ? renderSettings_.forInteraction() : renderSettings_;
  volumeRenderer_.draw(viewport(volumePos, volumeSize), camera_, center_, width_, opacity_,
                       0, 0, false, -1, false, settings);
  volumeRenderer_.draw(viewport(slicePos, sliceSize), camera_, center_, width_, opacity_,
                       0, 0, false, slice_, false, settings);
  if (treePending_ && !previewFrameReported_) {
    std::cout << "CT preview rendered while topology pending\n";
    previewFrameReported_ = true;
  }
  if (hasGraph)
    graphRenderer_.drawGraph(viewport(graphPos, graphSize), visible_, organ_.minimum, organ_.maximum,
                             0, false, selected_, false, graphView_, {}, {}, {}, false);

  auto *text = ImGui::GetBackgroundDrawList();
  const auto caption = [&](ImVec2 pos, const char *title) {
    const auto extent = ImGui::CalcTextSize(title);
    text->AddRectFilled({pos.x + 8, pos.y + 4}, {pos.x + extent.x + 16, pos.y + extent.y + 12},
                        IM_COL32(14, 20, 28, 225));
    text->AddText({pos.x + 12, pos.y + 8}, IM_COL32(210, 225, 235, 255), title);
  };
  caption(volumePos, "Direct volume rendering");
  caption(slicePos, "Axial CT");
  caption(graphTitlePos, hasGraph ? "Topology | Click a node" :
                        busy ? "Computing graph..." : "Compute graph to select a node");
  if (hasGraph) {
    const auto bounds = graphView_.bounds(organ_.minimum, organ_.maximum);
    for (int i = 1; i < 8; ++i) {
      const float value = glm::mix(bounds.z, bounds.w, i / 8.f);
      if (value < organ_.minimum || value > organ_.maximum) continue;
      char tick[48];
      std::snprintf(tick, sizeof(tick), "%.1f %s", value, field_ == 0 ? "HU" : "mm");
      text->AddText({graphTitlePos.x + 4, graphPos.y + graphSize.y * (1.f - i / 8.f) -
                        ImGui::GetFontSize() * .5f}, IM_COL32(210, 225, 235, 255), tick);
    }
  }
  return back;
}
} // namespace topology
