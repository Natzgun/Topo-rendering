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
  caseNumber_ = caseNumber;
  caseInput_ = caseNumber >= 0 ? caseNumber : 8;
  camera_.distance = 5.0f;
  graphCamera_.distance = 5.3f;
  if (field_ == 0)
    anatomicalAppearance();
  renderSettings_.contextOpacity = .15f;
  request(false, !(autoAnalyze || selected >= 0));
}
MedicalView::~MedicalView() {
  if (buildState_) buildState_->cancel = true;
}
void MedicalView::filterGraph() {
  visible_ = {};
  visibleNodes_.clear();
  visibleBranches_.clear();
  if (branches_) {
    visible_ = branches_->display(graph_, branchTransfer_->representative,
                                  visibleNodes_, visibleBranches_);
    const auto layout = graphLayout2D(visible_);
    for (unsigned i = 0; i < layout.size(); ++i)
      visible_.nodes[i].position = layout[i];
    for (auto &edge : visible_.edges)
      edge.path = {visible_.nodes[edge.from].position,
                   visible_.nodes[edge.to].position};
  } else {
    std::vector<int> map(graph_.nodes.size(), -1);
    for (unsigned i = 0; i < graph_.nodes.size(); ++i) {
      if (graph_.nodes[i].members.size() < static_cast<unsigned>(minimumSize_))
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
  }
  graphPositions_.clear();
  if (graph3D_)
    graphPositions_ = graphLayout3D(visible_, organ_.minimum, organ_.maximum);
  if (!regionSelectionActive_ && !studyBaselineActive_) select(-1);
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
          if (exploration_) return exploration_->nativeBranch.at(id);
          const auto region = segmentation_->voxelRegions.at(id);
          if (region.kind != ContourRegion::Kind::Outside) return branches_->owner(region);
          return std::nullopt;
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
  deactivateStudyBaseline();
  studyMetrics_.reset();
  if (node >= 0 && !branches_) studySelectionChanged();
  clearRegionSelection();
  updateRegionHighlights();
  if (branches_) {
    selectBranch(
        node < 0 ? -1
                 : static_cast<int>(
                       branchTransfer_->representative
                           [branches_->nodeBranch[visibleNodes_.at(node)]]));
    return;
  }
  selected_ = node;
  const auto *members = node < 0 ? nullptr : &visible_.nodes.at(node).members;
  volumeRenderer_.select(organ_, members);
  if (members && !members->empty()) {
    std::vector<unsigned> perSlice(organ_.dimensions.z, 0);
    for (unsigned id : *members)
      ++perSlice[organ_.coordinates(id).z];
    slice_ = static_cast<int>(
        std::max_element(perSlice.begin(), perSlice.end()) - perSlice.begin());
    sweep_ = std::clamp((visible_.nodes[node].position.y - organ_.minimum) /
                            std::max(0.001f, organ_.maximum - organ_.minimum),
                        0.f, 1.f);
    playing_ = false;
  }
}
bool MedicalView::frame(int fw, int fh) {
  // Capture before ImGui dismisses a popup or the slice gesture is cancelled.
  capturesEscape_ = sliceRegionDragging_ || ImGui::GetIO().WantCaptureKeyboard ||
      ImGui::IsPopupOpen(nullptr, ImGuiPopupFlags_AnyPopupId | ImGuiPopupFlags_AnyPopupLevel);
  receiveContinuousMeasures();
  receiveResult();
  const auto &io = ImGui::GetIO();
  const auto size = io.DisplaySize;
  const bool busy = pending_.valid();
  bool back = false;
  panel("CT header", {12, 12}, {size.x - 24, 150});
  if (ImGui::Button("Teaching surfaces"))
    back = true;
  ImGui::SameLine();
  ImGui::TextUnformatted("CT exploration");
  ImGui::SameLine();
  if (ImGui::SmallButton("Case...")) ImGui::OpenPopup("Medical cases");
  studyCaseEditor();
  ImGui::BeginDisabled(busy);
  ImGui::SetNextItemWidth(200);
  ImGui::BeginDisabled(fullCT_);
  if (ImGui::BeginCombo("ROI organ", source_ ? organName(*source_, label_) : organName(label_))) {
    if (source_)
      for (int label : source_->organs)
        if (ImGui::Selectable(organName(*source_, label), label_ == label)) {
          label_ = label;
          request();
        }
    ImGui::EndCombo();
  }
  ImGui::EndDisabled();
  if (mode_ != 5) {
    ImGui::SameLine();
    ImGui::SetNextItemWidth(260);
    if (ImGui::Combo("Field", &field_,
                     "CT intensity (HU)\0Superior height (mm)\0"))
      request();
  }
  ImGui::SetNextItemWidth(270);
  if (ImGui::Combo(
          "Graph", &mode_,
          "Mapper\0Merge tree (sublevels)\0Split tree (superlevels)\0Reeb "
           "preview (band adjacency)\0Contour tree (PL)\0Contour tree (trilinear)\0"))
    request();
  if (mode_ == 0 || mode_ == 3) {
    ImGui::SameLine();
    ImGui::SetNextItemWidth(72);
    ImGui::SliderInt("Bands", &intervals_, 4, 64);
    if (mode_ == 0) {
      ImGui::SameLine();
      ImGui::SetNextItemWidth(72);
      ImGui::SliderFloat("Overlap", &overlap_, 0.1f, 0.49f, "%.2f");
    }
  }
  ImGui::SameLine();
  if (ImGui::Button(mode_ == 5 ? "Compute tree" : "Recompute"))
    request(false, false);
  ImGui::SameLine();
  if (ImGui::Button("Domain / ROI...")) ImGui::OpenPopup("Analysis domain");
  const float domainWidth = std::min(460.f, size.x - 32);
  ImGui::SetNextWindowSizeConstraints({domainWidth, 0}, {domainWidth, size.y - 32});
  if (ImGui::BeginPopup("Analysis domain")) {
    int region = fullCT_ ? 2 : customBox_ ? 1 : 0;
    ImGui::SetNextItemWidth(-ImGui::CalcTextSize("Region").x - ImGui::GetStyle().ItemInnerSpacing.x);
    if (ImGui::Combo("Region", &region, "Organ box\0Custom box\0Full CT (expensive)\0")) {
      fullCT_ = region == 2;
      customBox_ = region == 1;
      if (customBox_ && loaded_) customBounds_ = {organ_.offset, organ_.offset + organ_.dimensions};
    }
    if (region == 0) {
      ImGui::SetNextItemWidth(240);
      ImGui::SliderFloat("Margin", &roiMarginMm_, 0, 100, "%.1f mm");
      if (source_ && source_->listSegmentation && (label_ == 1 || label_ == 2)) {
        ImGui::Checkbox("Include liver + tumor", &includeRelatedLabels_);
        if (ImGui::IsItemHovered() || ImGui::IsItemFocused())
          ImGui::SetTooltip("Off: bound only the selected label. All CT samples inside the box remain included.");
      }
    } else if (region == 1) {
      ImGui::TextUnformatted("Start (x, y, z)");
      ImGui::SetNextItemWidth(-1);
      ImGui::InputInt3("##First sample", &customBounds_.low.x);
      ImGui::TextUnformatted("End, exclusive (x, y, z)");
      ImGui::SetNextItemWidth(-1);
      ImGui::InputInt3("##End exclusive", &customBounds_.high.x);
    }
    bool validBox = true;
    if (source_ && region == 1)
      for (int a = 0; a < 3; ++a) {
        const bool validAxis = customBounds_.low[a] >= 0 &&
            customBounds_.low[a] <= source_->dimensions[a] - 2 &&
            customBounds_.high[a] >= customBounds_.low[a] + 2 &&
            customBounds_.high[a] <= source_->dimensions[a];
        if (!validAxis && validBox)
          ImGui::TextWrapped("%c: use 0 <= start < end <= %d, with at least 2 samples.",
                             'X' + a, source_->dimensions[a]);
        validBox &= validAxis;
      }
    if (region == 2) ImGui::TextDisabled("Analyzes the entire acquisition.");
    ImGui::Spacing();
    ImGui::BeginDisabled(!validBox);
    if (ImGui::Button(mode_ == 5 ? "Preview domain" : "Apply domain")) {
      ImGui::CloseCurrentPopup();
      request();
    }
    ImGui::EndDisabled();
    ImGui::SameLine();
    if (ImGui::Button("Close")) ImGui::CloseCurrentPopup();
    if (ImGui::CollapsingHeader("Cache")) {
      if (!treeCacheStatus_.empty()) ImGui::TextWrapped("%s", treeCacheStatus_.c_str());
      ImGui::TextWrapped("Computed topology is reused for the same field, box and algorithm parameters. CT loading and GPU uploads are separate.");
      ImGui::BeginDisabled(!validBox);
      if (ImGui::Button(mode_ == 5 ? "Rebuild tree (ignore cache)" : "Rebuild analysis (ignore cache)")) {
        ImGui::CloseCurrentPopup();
        request(true, false);
      }
      ImGui::EndDisabled();
    }
    if (ImGui::CollapsingHeader("ROI help")) {
      ImGui::TextWrapped("All samples inside the box are analyzed. Custom bounds use original CT indices, "
                        "not millimeters. Changing the box can change the tree.");
      ImGui::TextWrapped("Margins add context; they are not clinical safety margins.");
    }
    ImGui::EndPopup();
  }
  ImGui::EndDisabled();
  if (busy) {
    ImGui::TextUnformatted(mode_ == 5 && !treePending_ ? "Loading CT preview..." : "Computing on a worker thread...");
    if (treePending_ && buildState_) {
      const char *stages[]{"Cells", "Exact ordering", "Join sweep", "Split sweep", "Combination", "Ownership", "Measures",
                           "Cache fingerprint", "Reading cache", "Writing cache"};
      const auto done = buildState_->completed.load(), total = buildState_->total.load();
      ImGui::SameLine();
      ImGui::Text("%s: %zu / %zu", stages[unsigned(buildState_->stage.load())], done, total);
      ImGui::SameLine();
      if (ImGui::SmallButton("Cancel")) buildState_->cancel = true;
    }
  }
  else if (!error_.empty()) {
    ImGui::TextWrapped("%s", error_.c_str());
    if (ImGui::Button("Retry"))
      request();
  } else if (loaded_) {
    ImGui::Text("%u samples | Box %d x %d x %d | %s", organ_.count,
        organ_.dimensions.x, organ_.dimensions.y, organ_.dimensions.z,
        mode_ == 5 && !trilinear_ ? "CT preview only" :
        trilinear_ ? treeCacheHit_ ? "Tree: cached" : "Tree: computed" : "Graph ready");
    if (ImGui::IsItemHovered()) {
      ImGui::BeginTooltip();
      ImGui::Text("Original index offset: %d, %d, %d", organ_.offset.x, organ_.offset.y, organ_.offset.z);
      ImGui::Text("Full graph: %zu nodes / %zu edges / %d cycles", graph_.nodes.size(), graph_.edges.size(), graphCycles_);
      ImGui::Text("Visible: %zu nodes / %zu edges | %.0f FPS", visible_.nodes.size(), visible_.edges.size(), io.Framerate);
      if (!graph_.nodes.empty()) ImGui::Text("Analysis: %.0f ms", computeMs_);
      ImGui::EndTooltip();
    }
  }
  ImGui::End();
  if (!loaded_)
    return back;

  const float leftWidth = showGraph_ ? (size.x - 36) * 0.52f : size.x - 24;
  const float contentHeight = std::max(120.f, size.y - 405);
  const ImVec2 volumePos(12, 174), volumeSize(leftWidth, contentHeight * 0.59f);
  const ImVec2 slicePos(12, volumePos.y + volumeSize.y + 8),
      sliceSize(leftWidth, contentHeight * 0.41f - 8);
  const ImVec2 graphTitlePos(leftWidth + 24, 174);
  const bool hasGraph = mode_ != 5 || bool(trilinear_);
  const float axisGutter = graph3D_ || !hasGraph ? 0.f : 88.f;
  const ImVec2 graphPos(leftWidth + 24 + axisGutter, 234);
  const ImVec2 graphSize(std::max(1.f, size.x - leftWidth - 36 - axisGutter),
                         contentHeight - 60);
  const auto inside = [&](ImVec2 pos, ImVec2 sz) {
    return io.MousePos.x >= pos.x && io.MousePos.x < pos.x + sz.x &&
           io.MousePos.y >= pos.y && io.MousePos.y < pos.y + sz.y;
  };
  const float range = std::max(1.f, organ_.maximum - organ_.minimum);
  const bool viewMotion =
      !io.WantCaptureMouse &&
      (inside(volumePos, volumeSize) || (showGraph_ && inside(graphPos, graphSize)) ||
       inside(slicePos, sliceSize)) &&
      (ImGui::IsMouseDragging(ImGuiMouseButton_Left) || io.MouseWheel != 0);
  const auto displaySettings = [&] {
    if (viewMotion || ImGui::IsAnyItemActive() || playing_)
      volumeInteractionUntil_ = ImGui::GetTime() + 0.15;
    return ImGui::GetTime() < volumeInteractionUntil_
               ? renderSettings_.forInteraction() : renderSettings_;
  };
  volumeRenderer_.topologyEnabled((segmentation_ || trilinear_) && topologyRendering_ && !studyBaselineActive_);
  volumeRenderer_.anatomicalContext(showLiverContext_, liverContextExtinction_);
  const float sliceAspect = glm::length(glm::vec3(organ_.voxelToPatient[0])) * organ_.dimensions.x /
      (glm::length(glm::vec3(organ_.voxelToPatient[1])) * organ_.dimensions.y);
  const float sliceCorrection = (sliceSize.x / sliceSize.y) / sliceAspect;
  const auto sliceUv = [&] {
    return glm::vec2((io.MousePos.x - slicePos.x) / sliceSize.x,
                     1 - (io.MousePos.y - slicePos.y) / sliceSize.y);
  };
  if (!io.WantCaptureMouse) {
    if (hasGraph && regionalWorkflow_ && !io.KeyCtrl && !io.KeyShift &&
        inside(slicePos, sliceSize) && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
      if (const auto p = sliceNativeSample(sliceUv(), glm::ivec2(organ_.dimensions), sliceCorrection))
        linkSlicePoint(*p);
    }
    if (hasGraph && io.KeyCtrl && !io.KeyShift && inside(slicePos, sliceSize) &&
        ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
      if (const auto p = sliceNativeSample(sliceUv(), glm::ivec2(organ_.dimensions), sliceCorrection))
        linkGuidedSlice(*p);
    }
    if (hasGraph && io.KeyShift && !io.KeyCtrl && inside(slicePos, sliceSize) &&
        ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
      if (const auto p = sliceNativeSample(sliceUv(), glm::ivec2(organ_.dimensions), sliceCorrection)) {
        sliceRegionStart_ = *p;
        labelSlice_.reset();
        labelLinkStatus_.clear();
        sliceRegion_ = SliceRegion{glm::ivec3(*p, slice_), glm::ivec3(*p, slice_)};
        sliceRegionDragging_ = true;
        regionOwners_.clear();
        updateRegionHighlights();
      }
    }
    if (inside(volumePos, volumeSize)) {
      if (ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
        camera_.yaw -= io.MouseDelta.x * 0.008f;
        camera_.pitch =
            std::clamp(camera_.pitch + io.MouseDelta.y * 0.008f, -1.4f, 1.4f);
      }
      camera_.distance =
          std::clamp(camera_.distance - io.MouseWheel * 0.35f, 3.8f, 12.f);
    }
    if (inside(slicePos, sliceSize) && !sliceRegionDragging_)
      slice_ = std::clamp(slice_ + static_cast<int>(io.MouseWheel), 0,
                          organ_.dimensions.z - 1);
    if (hasGraph && ImGui::IsMouseClicked(ImGuiMouseButton_Right)) {
      const bool inSlice = inside(slicePos, sliceSize);
      if (inSlice && !branches_) {
        if (const auto p = sliceNativeSample(sliceUv(), glm::ivec2(organ_.dimensions), sliceCorrection))
          linkSlicePoint(*p);
      } else if ((segmentation_ || trilinear_) && topologyRendering_ &&
                 (inSlice || inside(volumePos, volumeSize))) {
        const auto pos = inSlice ? slicePos : volumePos;
        const auto sz = inSlice ? sliceSize : volumeSize;
        const glm::vec2 uv((io.MousePos.x - pos.x) / sz.x,
                           1 - (io.MousePos.y - pos.y) / sz.y);
        const float sx = fw / size.x, sy = fh / size.y;
        const int originalSlice = slice_;
        selectBranch(volumeRenderer_.pick(
            uv,
            {int(pos.x * sx), int((size.y - pos.y - sz.y) * sy), int(sz.x * sx),
             int(sz.y * sy)},
            camera_, topologyCenter_, topologyWidth_, opacity_,
            inSlice ? slice_ : -1, displaySettings(),
            glm::mix(organ_.minimum, organ_.maximum, sweep_),
            range / intervals_ * 0.15f, band_));
        if (inSlice)
          slice_ = originalSlice;
      }
    }
    if (showGraph_ && hasGraph && inside(graphPos, graphSize)) {
      if (ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
        graphDragging_ = true;
        graphMoved_ = false;
      }
      if (graph3D_)
        graphCamera_.distance = std::clamp(
            graphCamera_.distance - io.MouseWheel * 0.4f, 2.5f, 18.f);
      else if (io.MouseWheel != 0)
        graphView_.zoomAt(
            std::exp(io.MouseWheel * 0.2f),
            {io.MousePos.x - graphPos.x, io.MousePos.y - graphPos.y},
            {graphSize.x, graphSize.y});
    }
    if (showGraph_ && graphDragging_ && ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
      graphMoved_ = true;
      if (graph3D_) {
        graphCamera_.yaw -= io.MouseDelta.x * 0.008f;
        graphCamera_.pitch = std::clamp(
            graphCamera_.pitch + io.MouseDelta.y * 0.008f, -1.35f, 1.35f);
      } else
        graphView_.pan({io.MouseDelta.x, io.MouseDelta.y},
                       {graphSize.x, graphSize.y});
    }
    if (showGraph_ && graphDragging_ && ImGui::IsMouseReleased(ImGuiMouseButton_Left)) {
      if (!graphMoved_ && inside(graphPos, graphSize)) {
        const glm::vec2 pixel(io.MousePos.x - graphPos.x,
                              io.MousePos.y - graphPos.y);
        if (graph3D_)
          select(pickGraphNode(graphPositions_,
                               graphCamera_.matrix(graphSize.x / graphSize.y),
                               {graphSize.x, graphSize.y}, pixel));
        else {
          const auto p = graphView_.position(pixel, {graphSize.x, graphSize.y},
                                             organ_.minimum, organ_.maximum);
          const auto b = graphView_.bounds(organ_.minimum, organ_.maximum);
          const glm::vec2 units((b.y - b.x) / graphSize.x,
                                (b.w - b.z) / graphSize.y);
          int closest = -1;
          float distance = 12;
          for (unsigned i = 0; i < visible_.nodes.size(); ++i) {
            const float d =
                glm::length((visible_.nodes[i].position - p) / units);
            if (d < distance) {
              distance = d;
              closest = static_cast<int>(i);
            }
          }
          if (branches_ && closest < 0) {
            int branch = -1;
            float best = 10;
            for (unsigned i = 0; i < visible_.edges.size(); ++i) {
              const auto &edge = visible_.edges[i];
              const auto a = (visible_.nodes[edge.from].position - p) / units;
              const auto d = (visible_.nodes[edge.to].position -
                              visible_.nodes[edge.from].position) /
                             units;
              const float t = glm::clamp(
                  -glm::dot(a, d) / std::max(1e-10f, glm::dot(d, d)), 0.f, 1.f);
              const float distance = glm::length(a + t * d);
              if (distance < best) {
                best = distance;
                branch = visibleBranches_[i];
              }
            }
            selectBranch(branch);
          } else
            select(closest);
        }
      }
      graphDragging_ = false;
    }
  }
  if (sliceRegionDragging_) {
    if (io.WantCaptureMouse || ImGui::IsKeyPressed(ImGuiKey_Escape)) {
      sliceRegionDragging_ = false;
      sliceRegion_.reset();
      linkSliceRegion();
    } else {
      const auto p = *sliceNativeSample(sliceUv(), glm::ivec2(organ_.dimensions), sliceCorrection, true);
      sliceRegion_->low = glm::ivec3(glm::min(sliceRegionStart_, p), slice_);
      sliceRegion_->high = glm::ivec3(glm::max(sliceRegionStart_, p), slice_);
      if (ImGui::IsMouseReleased(ImGuiMouseButton_Left)) {
        sliceRegionDragging_ = false;
        linkSliceRegion();
        if (regionalWorkflow_) openExploration_ = true;
      }
    }
  }
  if (!ImGui::IsMouseDown(ImGuiMouseButton_Left))
    graphDragging_ = false;
  panel("CT controls", {12, size.y - 219}, {size.x - 24, 207});
  ImGui::Columns(2, "CT control columns", false);
  analysisControls();
  const float threshold = glm::mix(organ_.minimum, organ_.maximum, sweep_);
  ImGui::NextColumn();
  displayControls(range);
  ImGui::Columns(1);
  ImGui::End();

  if (branches_)
    branchEditor();
  studyEditor();

  const auto vp = [&](ImVec2 p, ImVec2 s) {
    const float sx = fw / size.x, sy = fh / size.y;
    return Viewport{static_cast<int>(p.x * sx),
                    static_cast<int>((size.y - p.y - s.y) * sy),
                    std::max(1, static_cast<int>(s.x * sx)),
                    std::max(1, static_cast<int>(s.y * sy))};
  };
  const float bandWidth = range / intervals_ * 0.15f;
  volumeRenderer_.segmentationGuide(segmentationGuide_);
  volumeRenderer_.hybridSettings(hybridSettings_);
  try {
  volumeRenderer_.draw(
      vp(volumePos, volumeSize), camera_,
       (segmentation_ || trilinear_) && topologyRendering_ && !studyBaselineActive_ ? topologyCenter_ : center_,
       (segmentation_ || trilinear_) && topologyRendering_ && !studyBaselineActive_ ? topologyWidth_ : width_, opacity_,
      threshold, bandWidth, band_, -1, false, displaySettings());
  } catch (const std::exception &error) {
    if (!hybridSettings_.enabled) throw;
    hybridError_ = error.what();
    hybridSettings_.enabled = false;
    volumeRenderer_.hybridSettings(hybridSettings_);
    volumeRenderer_.draw(vp(volumePos, volumeSize), camera_,
        (segmentation_ || trilinear_) && topologyRendering_ && !studyBaselineActive_ ? topologyCenter_ : center_,
        (segmentation_ || trilinear_) && topologyRendering_ && !studyBaselineActive_ ? topologyWidth_ : width_, opacity_,
        threshold, bandWidth, band_, -1, false, displaySettings());
  }
  volumeRenderer_.draw(vp(slicePos, sliceSize), camera_, center_, width_,
                       opacity_, threshold, bandWidth, band_, slice_);
  if (treePending_ && !previewFrameReported_) {
    std::cout << "CT preview rendered while topology pending\n";
    previewFrameReported_ = true;
  }
  if (showGraph_ && hasGraph && graph3D_)
    graphRenderer_.drawGraph3D(vp(graphPos, graphSize), visible_,
                               graphPositions_, graphCamera_, organ_.minimum,
                               organ_.maximum, threshold, selected_, regionNodeHighlights_, regionEdgeHighlights_);
  else if (showGraph_ && hasGraph)
    graphRenderer_.drawGraph(vp(graphPos, graphSize), visible_, organ_.minimum,
                             organ_.maximum, threshold, false, selected_,
                              mode_ == 0, graphView_, regionNodeHighlights_, regionEdgeHighlights_);
  // Scene annotations belong above the OpenGL image, but below every ImGui window.
  auto *text = ImGui::GetBackgroundDrawList();
  if (showGraph_ && branches_ && selectedBranch_ >= 0) {
    const auto bounds = graphView_.bounds(organ_.minimum, organ_.maximum);
    const auto matrix = graphCamera_.matrix(graphSize.x / graphSize.y);
    const auto screen = [&](unsigned node) {
      glm::vec2 uv;
      if (graph3D_) {
        const auto p = matrix * glm::vec4(graphPositions_[node], 1);
        if (p.w <= 0) return ImVec2(-1e6f, -1e6f);
        uv = glm::vec2(p) / p.w * 0.5f + 0.5f;
      } else {
        const auto p = visible_.nodes[node].position;
        uv = {(p.x - bounds.x) / (bounds.y - bounds.x),
              (p.y - bounds.z) / (bounds.w - bounds.z)};
      }
      return ImVec2(graphPos.x + uv.x * graphSize.x,
                    graphPos.y + (1 - uv.y) * graphSize.y);
    };
    text->PushClipRect(
        graphPos, {graphPos.x + graphSize.x, graphPos.y + graphSize.y}, true);
    for (unsigned i = 0; i < visible_.edges.size(); ++i)
      if (visibleBranches_[i] == static_cast<unsigned>(selectedBranch_)) {
        const auto &edge = visible_.edges[i];
        text->AddLine(screen(edge.from), screen(edge.to),
                      IM_COL32(255, 194, 76, 255), 3.f);
      }
    text->PopClipRect();
  }
  if (sliceRegion_ && sliceRegion_->low.z <= slice_ && slice_ <= sliceRegion_->high.z) {
    const auto screen = [&](glm::vec2 p) {
      const auto uv = sliceScreenUv(p / glm::vec2(organ_.dimensions), sliceCorrection);
      return ImVec2(slicePos.x + uv.x * sliceSize.x, slicePos.y + (1 - uv.y) * sliceSize.y);
    };
    text->PushClipRect(slicePos, {slicePos.x + sliceSize.x, slicePos.y + sliceSize.y}, true);
    if (labelSlice_) {
      for (int y = sliceRegion_->low.y; y <= sliceRegion_->high.y; ++y)
        for (int x = sliceRegion_->low.x; x <= sliceRegion_->high.x; ++x) {
          if (!labelSlice_->contains({x, y, slice_})) continue;
          for (int axis = 0; axis < 2; ++axis) for (int sign : {-1, 1}) {
            glm::ivec3 neighbor(x, y, slice_); neighbor[axis] += sign;
            if (labelSlice_->contains(neighbor)) continue;
            glm::vec2 a(x, y), b(x, y);
            a[axis] += sign > 0 ? 1 : 0;
            b = a; b[1-axis] += 1;
            text->AddLine(screen(a), screen(b), IM_COL32(100, 195, 255, 255), 2.f);
          }
        }
    } else text->AddRect(screen({sliceRegion_->low.x, sliceRegion_->high.y + 1}),
                  screen({sliceRegion_->high.x + 1, sliceRegion_->low.y}), IM_COL32(100, 195, 255, 255), 0.f, 2.f);
    text->PopClipRect();
  }
  const auto caption = [&](ImVec2 p, const char *title) {
    const auto extent = ImGui::CalcTextSize(title);
    text->AddRectFilled({p.x + 8, p.y + 4},
                        {p.x + extent.x + 16, p.y + extent.y + 12},
                        IM_COL32(14, 20, 28, 225));
    text->AddText({p.x + 12, p.y + 8}, IM_COL32(210, 225, 235, 255), title);
  };
  caption(volumePos, studyBaselineActive_ ? studyConnected_ ? "Volume / HU + connected" : "Volume / HU interval"
                    : branches_ && topologyRendering_ ? "Volume / branches" : "Volume");
  caption({volumePos.x, volumePos.y + volumeSize.y - 26},
          "Research only");
  if (renderSettings_.adaptiveQuality &&
      ImGui::GetTime() < volumeInteractionUntil_)
    caption({volumePos.x, volumePos.y + volumeSize.y - 50},
            "Interactive sampling");
  if ((studyBaselineActive_ ? studyBaselineSamples_ > 0 :
       selectedBranch_ >= 0 || (regionSelectionActive_ && !selectedRegionIds_.empty())) &&
      (renderSettings_.revealFocus || renderSettings_.contextOpacity < 1.f))
    caption({volumePos.x, volumePos.y + 24},
            "Focus + context");
  text->PushClipRect(slicePos, {slicePos.x + sliceSize.x, slicePos.y + sliceSize.y}, true);
  caption(slicePos, regionalWorkflow_ ? "CT | Click: seed | Shift-drag: region | Ctrl-click: guide"
                                     : "CT slice | Ctrl-click: guide | Shift-drag: region");
  if (sliceRegion_) {
    char sliceCaption[120];
    if (labelSlice_)
      std::snprintf(sliceCaption, sizeof(sliceCaption), "Label %u | %u samples at k=%d | %u %s linked",
          unsigned(labelSlice_->label), labelSlice_->samples, sliceRegion_->low.z, regionMatched_, branches_ ? "branches" : "nodes");
    else std::snprintf(sliceCaption, sizeof(sliceCaption), "Box k=%d..%d | %u visible %s linked",
                   sliceRegion_->low.z, sliceRegion_->high.z, regionMatched_, branches_ ? "branches" : "nodes");
    caption({slicePos.x, slicePos.y + 24}, sliceCaption);
  }
  if (!labelLinkStatus_.empty()) caption({slicePos.x, slicePos.y + sliceSize.y - 26}, labelLinkStatus_.c_str());
  text->PopClipRect();
  if (!showGraph_) return back;
  caption(graphTitlePos, !hasGraph ? "Topology"
                         : mode_ == 0 ? "Mapper"
                         : mode_ == 1 ? "Merge tree"
                         : mode_ == 2 ? "Split tree"
                         : mode_ == 3 ? "Reeb preview / approximate"
                         : mode_ == 5 ? "Contour tree / trilinear"
                                      : "Contour tree / PL");
  char bounds[120];
  std::snprintf(bounds, sizeof(bounds), "%.1f .. %.1f %s | %u components",
                organ_.minimum, organ_.maximum, field_ == 0 ? "HU" : "mm",
                graphComponents_);
  caption({graphTitlePos.x, graphTitlePos.y + 22}, mode_ == 5 && !trilinear_
      ? treePending_ ? "Computing tree..."
                     : "Compute tree to explore branches."
      : bounds);
  if (hasGraph && !graph3D_) {
    const auto b = graphView_.bounds(organ_.minimum, organ_.maximum);
    const int digits = std::clamp(static_cast<int>(std::ceil(-std::log10(
                                      std::max(1e-6f, (b.w - b.z) / 8)))) +
                                      1,
                                  1, 5);
    for (int i = 1; i < 8; ++i) {
      const float value = b.z + (b.w - b.z) * i / 8;
      if (value < organ_.minimum || value > organ_.maximum)
        continue;
      char tick[48];
      std::snprintf(tick, sizeof(tick), "%.*f", digits, value);
      text->PushClipRect({graphTitlePos.x, graphPos.y},
                         {graphPos.x - 4, graphPos.y + graphSize.y}, true);
      text->AddText({graphTitlePos.x + 4, graphPos.y +
                                              graphSize.y * (1.f - i / 8.f) -
                                              ImGui::GetFontSize() * 0.5f},
                    IM_COL32(210, 225, 235, 255), tick);
      text->PopClipRect();
    }
  }
  return back;
}
} // namespace topology
