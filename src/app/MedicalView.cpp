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
                         bool autoAnalyze, bool autoContinuousMeasures)
    : directory_(std::move(directory)), fullCT_(fullCT), roiMarginMm_(roiMarginMm),
      includeRelatedLabels_(includeRelatedLabels), autoContinuousMeasures_(autoContinuousMeasures),
      label_(organ), field_(field),
      mode_(mode), initialSelection_(selected) {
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
  select(-1);
}
void MedicalView::select(int node) {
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
  ImGui::TextUnformatted("CT LAB / rectangular analysis domain");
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
  ImGui::SameLine();
  ImGui::SetNextItemWidth(260);
  ImGui::BeginDisabled(mode_ == 5);
  if (ImGui::Combo("Field", &field_,
                   "CT intensity (HU)\0Superior height (mm)\0"))
    request();
  ImGui::EndDisabled();
  ImGui::SetNextItemWidth(270);
  if (ImGui::Combo(
          "Graph", &mode_,
          "Mapper\0Merge tree (sublevels)\0Split tree (superlevels)\0Reeb "
           "preview (band adjacency)\0Contour tree (PL)\0Contour tree (trilinear)\0"))
    request();
  ImGui::BeginDisabled(mode_ == 1 || mode_ == 2 || mode_ == 4 || mode_ == 5);
  ImGui::SameLine();
  ImGui::SetNextItemWidth(100);
  ImGui::SliderInt("Bands", &intervals_, 4, 64);
  ImGui::SameLine();
  ImGui::SetNextItemWidth(100);
  ImGui::SliderFloat("Overlap", &overlap_, 0.1f, 0.49f, "%.2f");
  ImGui::EndDisabled();
  ImGui::SameLine();
  if (ImGui::Button(mode_ == 5 ? "Compute tree" : "Recompute"))
    request(false, false);
  ImGui::SameLine();
  if (ImGui::Button("Domain / ROI...")) ImGui::OpenPopup("Analysis domain");
  if (ImGui::BeginPopup("Analysis domain")) {
    ImGui::Checkbox("Full CT (expensive)", &fullCT_);
    ImGui::BeginDisabled(fullCT_);
    ImGui::BeginDisabled(customBox_);
    ImGui::SliderFloat("Organ margin (mm)", &roiMarginMm_, 0, 100, "%.1f");
    ImGui::Checkbox("Include related LiST liver + tumor labels", &includeRelatedLabels_);
    ImGui::TextWrapped("Uncheck for a box around only the selected label, e.g. tumor. "
                      "All surrounding samples inside the box still participate.");
    ImGui::EndDisabled();
    if (source_) {
      if (ImGui::Checkbox("Custom voxel box", &customBox_) && customBox_) {
        customBounds_ = {organ_.offset, organ_.offset + organ_.dimensions};
      }
      if (customBox_) {
        ImGui::InputInt3("First sample (x,y,z)", &customBounds_.low.x);
        ImGui::InputInt3("End exclusive (x,y,z)", &customBounds_.high.x);
        ImGui::TextWrapped("Original CT indices. Each axis needs at least two samples. "
                          "Custom bounds replace the organ margin.");
      }
    }
    ImGui::EndDisabled();
    ImGui::TextWrapped("All algorithms analyze the full box, not just the organ or tumor mask. "
                      "Changing the domain can change the graph. The margin is "
                      "clipped at CT boundaries; it is not a clinical safety margin.");
    if (mode_ == 5) {
      if (!treeCacheStatus_.empty()) ImGui::TextWrapped("%s", treeCacheStatus_.c_str());
      ImGui::TextWrapped("Completed trilinear trees persist in the dataset's .cache/trilinear-v1 folder. "
                        "Branch measures are refreshed after loading a tree.");
    }
    bool validBox = true;
    if (source_ && customBox_ && !fullCT_)
      for (int a = 0; a < 3; ++a)
        validBox &= customBounds_.low[a] >= 0 &&
            customBounds_.low[a] <= source_->dimensions[a] - 2 &&
            customBounds_.high[a] >= customBounds_.low[a] + 2 &&
            customBounds_.high[a] <= source_->dimensions[a];
    if (!validBox) ImGui::TextUnformatted("Invalid box: check CT bounds and axis lengths.");
    ImGui::BeginDisabled(!validBox);
    if (mode_ == 5)
      ImGui::TextWrapped("Apply domain previews the CT first. Compute tree starts exact analysis. "
                        "The volume and slices remain interactive while it runs.");
    if (ImGui::Button(mode_ == 5 ? "Preview domain" : "Apply domain")) {
      ImGui::CloseCurrentPopup();
      request();
    }
    if (mode_ == 5 && ImGui::Button("Rebuild tree (ignore cache)")) {
      ImGui::CloseCurrentPopup();
      request(true, false);
    }
    ImGui::EndDisabled();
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

  const float leftWidth = (size.x - 36) * 0.52f;
  const float contentHeight = std::max(120.f, size.y - 405);
  const ImVec2 volumePos(12, 174), volumeSize(leftWidth, contentHeight * 0.59f);
  const ImVec2 slicePos(12, volumePos.y + volumeSize.y + 8),
      sliceSize(leftWidth, contentHeight * 0.41f - 8);
  const ImVec2 graphTitlePos(leftWidth + 24, 174);
  const float axisGutter = graph3D_ ? 0.f : 88.f;
  const ImVec2 graphPos(leftWidth + 24 + axisGutter, 234);
  const ImVec2 graphSize(size.x - leftWidth - 36 - axisGutter,
                         contentHeight - 60);
  const auto inside = [&](ImVec2 pos, ImVec2 sz) {
    return io.MousePos.x >= pos.x && io.MousePos.x < pos.x + sz.x &&
           io.MousePos.y >= pos.y && io.MousePos.y < pos.y + sz.y;
  };
  const float range = std::max(1.f, organ_.maximum - organ_.minimum);
  const bool viewMotion =
      !io.WantCaptureMouse &&
      (inside(volumePos, volumeSize) || inside(graphPos, graphSize) ||
       inside(slicePos, sliceSize)) &&
      (ImGui::IsMouseDragging(ImGuiMouseButton_Left) || io.MouseWheel != 0);
  const auto displaySettings = [&] {
    if (viewMotion || ImGui::IsAnyItemActive() || playing_)
      volumeInteractionUntil_ = ImGui::GetTime() + 0.15;
    return ImGui::GetTime() < volumeInteractionUntil_
               ? renderSettings_.forInteraction() : renderSettings_;
  };
  volumeRenderer_.topologyEnabled((segmentation_ || trilinear_) && topologyRendering_);
  volumeRenderer_.anatomicalContext(showLiverContext_, liverContextExtinction_);
  if (!io.WantCaptureMouse) {
    if (inside(volumePos, volumeSize)) {
      if (ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
        camera_.yaw -= io.MouseDelta.x * 0.008f;
        camera_.pitch =
            std::clamp(camera_.pitch + io.MouseDelta.y * 0.008f, -1.4f, 1.4f);
      }
      camera_.distance =
          std::clamp(camera_.distance - io.MouseWheel * 0.35f, 3.8f, 12.f);
    }
    if (inside(slicePos, sliceSize))
      slice_ = std::clamp(slice_ + static_cast<int>(io.MouseWheel), 0,
                          organ_.dimensions.z - 1);
    if ((segmentation_ || trilinear_) && topologyRendering_ &&
        ImGui::IsMouseClicked(ImGuiMouseButton_Right)) {
      const bool inSlice = inside(slicePos, sliceSize);
      if (inSlice || inside(volumePos, volumeSize)) {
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
    if (inside(graphPos, graphSize)) {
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
    if (graphDragging_ && ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
      graphMoved_ = true;
      if (graph3D_) {
        graphCamera_.yaw -= io.MouseDelta.x * 0.008f;
        graphCamera_.pitch = std::clamp(
            graphCamera_.pitch + io.MouseDelta.y * 0.008f, -1.35f, 1.35f);
      } else
        graphView_.pan({io.MouseDelta.x, io.MouseDelta.y},
                       {graphSize.x, graphSize.y});
    }
    if (graphDragging_ && ImGui::IsMouseReleased(ImGuiMouseButton_Left)) {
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

  const auto vp = [&](ImVec2 p, ImVec2 s) {
    const float sx = fw / size.x, sy = fh / size.y;
    return Viewport{static_cast<int>(p.x * sx),
                    static_cast<int>((size.y - p.y - s.y) * sy),
                    std::max(1, static_cast<int>(s.x * sx)),
                    std::max(1, static_cast<int>(s.y * sy))};
  };
  const float bandWidth = range / intervals_ * 0.15f;
  volumeRenderer_.draw(
      vp(volumePos, volumeSize), camera_,
      (segmentation_ || trilinear_) && topologyRendering_ ? topologyCenter_ : center_,
      (segmentation_ || trilinear_) && topologyRendering_ ? topologyWidth_ : width_, opacity_,
      threshold, bandWidth, band_, -1, false, displaySettings());
  volumeRenderer_.draw(vp(slicePos, sliceSize), camera_, center_, width_,
                       opacity_, threshold, bandWidth, band_, slice_);
  if (treePending_ && !previewFrameReported_) {
    std::cout << "CT preview rendered while topology pending\n";
    previewFrameReported_ = true;
  }
  if (graph3D_)
    graphRenderer_.drawGraph3D(vp(graphPos, graphSize), visible_,
                               graphPositions_, graphCamera_, organ_.minimum,
                               organ_.maximum, threshold, selected_);
  else
    graphRenderer_.drawGraph(vp(graphPos, graphSize), visible_, organ_.minimum,
                             organ_.maximum, threshold, false, selected_,
                             mode_ == 0, graphView_);
  // Scene annotations belong above the OpenGL image, but below every ImGui window.
  auto *text = ImGui::GetBackgroundDrawList();
  if (branches_ && selectedBranch_ >= 0) {
    const auto bounds = graphView_.bounds(organ_.minimum, organ_.maximum);
    const auto matrix = graphCamera_.matrix(graphSize.x / graphSize.y);
    const auto screen = [&](unsigned node) {
      glm::vec2 uv;
      if (graph3D_) {
        const auto p = matrix * glm::vec4(graphPositions_[node], 1);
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
  const auto caption = [&](ImVec2 p, const char *title) {
    const auto extent = ImGui::CalcTextSize(title);
    text->AddRectFilled({p.x + 8, p.y + 4},
                        {p.x + extent.x + 16, p.y + extent.y + 12},
                        IM_COL32(14, 20, 28, 225));
    text->AddText({p.x + 12, p.y + 8}, IM_COL32(210, 225, 235, 255), title);
  };
  caption(volumePos, branches_ && topologyRendering_
                         ? trilinear_ ? "Trilinear branch DVR / right-click: select"
                                      : "PL branch DVR / right-click: select"
                         : "DVR / drag to orbit");
  caption({volumePos.x, volumePos.y + volumeSize.y - 26},
          "Research only / not validated for surgical planning");
  if (renderSettings_.adaptiveQuality &&
      ImGui::GetTime() < volumeInteractionUntil_)
    caption({volumePos.x, volumePos.y + volumeSize.y - 50},
            "Interactive preview / full sampling on release");
  if (branches_ && topologyRendering_ && selectedBranch_ >= 0 &&
      (renderSettings_.revealFocus || renderSettings_.contextOpacity < 1.f))
    caption({volumePos.x, volumePos.y + 24},
            "Focus transparency active / anatomy unchanged");
  caption(slicePos, "Native CT slice / scroll to browse");
  caption(graphTitlePos, mode_ == 0   ? "MAPPER / HU or height"
                         : mode_ == 1 ? "MERGE FOREST / sublevels"
                         : mode_ == 2 ? "SPLIT FOREST / superlevels"
                         : mode_ == 3 ? "REEB PREVIEW / finite bands"
                         : mode_ == 5 ? trilinear_ ? "CONTOUR TREE / native trilinear"
                                                  : "CT PREVIEW / topology not available yet"
                                      : "CONTOUR FOREST / tetrahedral PL");
  char bounds[120];
  std::snprintf(bounds, sizeof(bounds), "%.1f .. %.1f %s | %u components",
                organ_.minimum, organ_.maximum, field_ == 0 ? "HU" : "mm",
                graphComponents_);
  caption({graphTitlePos.x, graphTitlePos.y + 22}, mode_ == 5 && !trilinear_
      ? treePending_ ? "Computing exact tree; CT views remain interactive"
                     : "Adjust Domain / ROI, then press Compute tree"
      : bounds);
  if (!graph3D_) {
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
  if (mode_ == 3)
    caption({graphTitlePos.x, graphTitlePos.y + 44},
            "Approximation, not exact Reeb extraction.");
  else if (graph3D_)
    caption({graphTitlePos.x, graphTitlePos.y + 44},
            "Drag: orbit | Scroll: zoom | Click: ROI");
  else
    caption({graphTitlePos.x, graphTitlePos.y + 44},
            "Drag: pan | Scroll: zoom | Click: ROI");
  return back;
}
} // namespace topology
