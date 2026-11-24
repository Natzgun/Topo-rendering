#include "topology/app/IntensityView.hpp"
#include "topology/medical/VolumeTopology.hpp"
#include <imgui.h>
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace topology {
namespace {
void panel(const char *name, ImVec2 position, ImVec2 size) {
  ImGui::SetNextWindowPos(position);
  ImGui::SetNextWindowSize(size);
  ImGui::Begin(name, nullptr,
               ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove |
                   ImGuiWindowFlags_NoSavedSettings);
}
} // namespace
IntensityView::IntensityView(float threshold)
    : volume_(makeIntensityExample()), tree_(intensityExampleTree(volume_)),
      threshold_(threshold) {
  camera_.distance = 4.7f;
  // Only the layout/annotations are prescribed; the tree is computed from
  // voxels.
  for (auto &node : tree_.nodes) {
    if (node.interval == GraphNode::superarcRegionInterval) continue;
    const float f = node.position.y;
    node.position.x = f < 24 ? -0.65f : f < 59 ? 0.65f : 0;
    node.label = f < 24   ? "A: 20 HU"
                 : f < 59 ? "B: 25 HU"
                 : f < 89 ? "Join: 60 HU"
                          : "90 HU plateau";
  }
  for (const auto &edge : tree_.edges) {
    auto &a = tree_.nodes[edge.from], &b = tree_.nodes[edge.to];
    auto &region = a.interval == GraphNode::superarcRegionInterval ? a : b;
    const auto &critical = a.interval == GraphNode::superarcRegionInterval ? b : a;
    region.position.x += .5f * critical.position.x;
  }
  for (auto &edge : tree_.edges)
    edge.path = {tree_.nodes[edge.from].position,
                 tree_.nodes[edge.to].position};
  volumeRenderer_.upload(volume_);
}

int IntensityView::frame(int fw, int fh) {
  const auto &io = ImGui::GetIO();
  const auto size = io.DisplaySize;
  int destination = -1;
  panel("HU example header", {12, 12}, {size.x - 24, 112});
  ImGui::TextUnformatted("TOPOLOGY LAB / teaching examples");
  int example = 5;
  ImGui::SetNextItemWidth(235);
  if (ImGui::Combo("Example", &example,
                   "Vertical torus\0Sphere\0Horizontal torus\0Branched "
                   "torus\0Twin peaks\0HU pockets (volume)\0"))
    if (example < 5)
      destination = example;
  ImGui::SameLine();
  if (ImGui::Button("Real CT organs"))
    destination = 6;
  ImGui::TextWrapped("Synthetic volume, not a patient scan. Reveal HU <= t, "
                     "not a height cut.");
  ImGui::End();

  const float left = (size.x - 36) * 0.52f,
              content = std::max(120.f, size.y - 414);
  const ImVec2 volumePos(12, 174), volumeSize(left, content * 0.58f);
  const ImVec2 slicePos(12, 174 + volumeSize.y + 8),
      sliceSize(left, content - volumeSize.y - 8);
  const ImVec2 graphPos(left + 24, 174), graphSize(size.x - left - 36, content);
  const auto inside = [&](ImVec2 p, ImVec2 s) {
    return io.MousePos.x >= p.x && io.MousePos.x < p.x + s.x &&
           io.MousePos.y >= p.y && io.MousePos.y < p.y + s.y;
  };
  if (!io.WantCaptureKeyboard && ImGui::IsKeyPressed(ImGuiKey_Space))
    playing_ = !playing_;
  if (playing_) {
    threshold_ = std::min(90.f, threshold_ + io.DeltaTime * 10);
    if (threshold_ >= 90)
      playing_ = false;
  }
  if (!io.WantCaptureMouse) {
    if (inside(volumePos, volumeSize)) {
      if (ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
        camera_.yaw -= io.MouseDelta.x * 0.008f;
        camera_.pitch =
            std::clamp(camera_.pitch + io.MouseDelta.y * 0.008f, -1.4f, 1.4f);
      }
      camera_.distance =
          std::clamp(camera_.distance - io.MouseWheel * 0.3f, 3.5f, 10.f);
    }
    if (inside(slicePos, sliceSize))
      slice_ = std::clamp(slice_ + static_cast<int>(io.MouseWheel), 0,
                          volume_.dimensions.z - 1);
    if (inside(graphPos, graphSize)) {
      if (ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
        dragging_ = true;
        moved_ = false;
      }
      if (io.MouseWheel != 0)
        graphView_.zoomAt(
            std::exp(io.MouseWheel * 0.2f),
            {io.MousePos.x - graphPos.x, io.MousePos.y - graphPos.y},
            {graphSize.x, graphSize.y});
    }
    if (dragging_ && ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
      moved_ = true;
      graphView_.pan({io.MouseDelta.x, io.MouseDelta.y},
                     {graphSize.x, graphSize.y});
    }
    if (dragging_ && ImGui::IsMouseReleased(ImGuiMouseButton_Left)) {
      if (!moved_ && inside(graphPos, graphSize)) {
        const auto p = graphView_.position(
            {io.MousePos.x - graphPos.x, io.MousePos.y - graphPos.y},
            {graphSize.x, graphSize.y}, 19, 90);
        const auto b = graphView_.bounds(19, 90);
        const glm::vec2 units((b.y - b.x) / graphSize.x,
                              (b.w - b.z) / graphSize.y);
        selected_ = -1;
        float distance = 12;
        for (unsigned i = 0; i < tree_.nodes.size(); ++i) {
          const float d = glm::length((tree_.nodes[i].position - p) / units);
          if (d < distance) {
            distance = d;
            selected_ = static_cast<int>(i);
          }
        }
        volumeRenderer_.select(
            volume_, selected_ < 0 ? nullptr : &tree_.nodes[selected_].members);
        if (selected_ >= 0) {
          threshold_ = tree_.nodes[selected_].position.y;
          playing_ = false;
        }
      }
      dragging_ = false;
    }
  }
  if (!ImGui::IsMouseDown(ImGuiMouseButton_Left))
    dragging_ = false;

  panel("HU lesson controls", {12, size.y - 224}, {size.x - 24, 212});
  ImGui::Columns(2, "HU lesson columns", false);
  ImGui::TextUnformatted("INTENSITY SWEEP / HU <= t");
  ImGui::SetNextItemWidth(-8);
  if (ImGui::SliderFloat("##HU threshold", &threshold_, 19, 90, "t = %.1f HU"))
    playing_ = false;
  if (ImGui::Button(playing_ ? "Pause" : "Play")) {
    if (threshold_ >= 90)
      threshold_ = 19;
    playing_ = !playing_;
  }
  ImGui::SameLine();
  if (ImGui::Button("Reset")) {
    threshold_ = 19;
    playing_ = false;
  }
  ImGui::SameLine();
  if (ImGui::Button("Next event")) {
    playing_ = false;
    for (float event : {20.f, 25.f, 60.f, 90.f})
      if (event > threshold_ + 0.001f) {
        threshold_ = event;
        break;
      }
  }
  for (float value : {24.f, 40.f, 60.f, 90.f}) {
    if (value != 24)
      ImGui::SameLine();
    char label[24];
    std::snprintf(label, sizeof(label), "%.0f HU", value);
    if (ImGui::Button(label)) {
      threshold_ = value;
      playing_ = false;
    }
  }
  if (threshold_ != lastThreshold_) {
    state_ = sublevelState(volume_, threshold_);
    lastThreshold_ = threshold_;
  }
  ImGui::Text("%u component(s) / %u of %u voxels", state_.components,
              state_.voxels, volume_.count);
  ImGui::TextDisabled("Cyan: included | Gray: future | Gold: ROI");
  ImGui::NextColumn();
  ImGui::TextUnformatted("WHY THE TREE CHANGES");
  ImGui::TextWrapped(
      "%s", threshold_ < 20 ? "No voxel qualifies yet."
            : threshold_ < 25
                ? "Region A appears at 20 HU. There is one connected component."
            : threshold_ < 60
                ? "A and B qualify, but no included voxel path joins them. "
                  "There are two components."
                : "At 60 HU the middle bridge enters and joins A with B. "
                  "Higher thresholds grow this single component.");
  ImGui::TextWrapped("The domain stays fixed. This is an interior intensity "
                     "sweep, not a horizontal cut or a tissue classifier.");
  if (ImGui::SmallButton("Reset graph view"))
    graphView_ = {};
  ImGui::SameLine();
  if (ImGui::SmallButton("Clear selection")) {
    selected_ = -1;
    volumeRenderer_.select(volume_, nullptr);
  }
  ImGui::TextDisabled("Gold graph line: current HU threshold, not height.");
  ImGui::Columns(1);
  ImGui::End();

  const auto vp = [&](ImVec2 p, ImVec2 s) {
    return Viewport{static_cast<int>(p.x * fw / size.x),
                    static_cast<int>((size.y - p.y - s.y) * fh / size.y),
                    std::max(1, static_cast<int>(s.x * fw / size.x)),
                    std::max(1, static_cast<int>(s.y * fh / size.y))};
  };
  volumeRenderer_.draw(vp(volumePos, volumeSize), camera_, 55, 70, 1.0f,
                       threshold_, 0, false, -1, true);
  volumeRenderer_.draw(vp(slicePos, sliceSize), camera_, 55, 70, 1.0f,
                       threshold_, 0, false, slice_, true);
  graphRenderer_.drawGraph(vp(graphPos, graphSize), tree_, 19, 90, threshold_,
                           true, selected_, false, graphView_);
  auto *text = ImGui::GetForegroundDrawList();
  const auto caption = [&](ImVec2 p, const char *value) {
    text->AddText(p, IM_COL32(210, 225, 235, 255), value);
  };
  caption({12, 134}, "VOLUME / only voxels with HU <= t");
  caption({graphPos.x, 134}, "COMPUTED MERGE TREE / vertical axis: HU");
  caption({graphPos.x, 154}, "Drag: pan | Scroll: zoom | Click: inspect event");
  caption({slicePos.x + 8, slicePos.y + 6},
          "CT-like slice / A left, B right / scroll to browse");
  const auto b = graphView_.bounds(19, 90);
  text->PushClipRect(
      graphPos, {graphPos.x + graphSize.x, graphPos.y + graphSize.y}, true);
  for (const auto &node : tree_.nodes) {
    ImVec2 p(
        graphPos.x + (node.position.x - b.x) / (b.y - b.x) * graphSize.x + 14,
        graphPos.y + (b.w - node.position.y) / (b.w - b.z) * graphSize.y - 12);
    p.x = std::clamp(p.x, graphPos.x + 8,
                     graphPos.x + graphSize.x -
                         ImGui::CalcTextSize(node.label.c_str()).x - 8);
    text->AddText(p,
                  node.position.y <= threshold_ ? IM_COL32(235, 240, 245, 255)
                                                : IM_COL32(110, 125, 140, 255),
                  node.label.c_str());
  }
  text->PopClipRect();
  return destination;
}
} // namespace topology
