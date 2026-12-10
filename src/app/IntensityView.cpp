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
      terrain_(intensityTerrain(volume_, 12)),
      profile_(intensityProfile(volume_, 16, 12)), threshold_(threshold) {
  camera_.distance = 4.7f;
  terrainCamera_.yaw = 0;
  terrainCamera_.pitch = 0.62f;
  terrainCamera_.distance = 5.6f;
  graphRenderer_.setSurface(terrain_.mesh);
  // Only the layout/annotations are prescribed; the tree is computed from
  // voxels.
  for (auto &node : tree_.nodes) {
    // Arc regions stay clickable; only the critical events carry text.
    if (node.interval == GraphNode::superarcRegionInterval) {
      node.label.clear();
      continue;
    }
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
  ImGui::SameLine(0, 24);
  ImGui::TextUnformatted("3D view:");
  ImGui::SameLine();
  if (ImGui::RadioButton("Slice as terrain", terrainView_)) terrainView_ = true;
  ImGui::SameLine();
  if (ImGui::RadioButton("Volume", !terrainView_)) terrainView_ = false;
  ImGui::TextWrapped(
      "Synthetic volume, not a patient scan. On the torus f(x,y,z) = y (height); "
      "here f(voxel) = its HU. Draw a slice with height = HU and the HU sweep "
      "becomes the torus sweep: a horizontal plane rising through a landscape.");
  ImGui::End();

  const float left = (size.x - 36) * 0.52f,
              content = std::max(120.f, size.y - 446);
  const ImVec2 volumePos(12, 174), volumeSize(left, content * 0.58f);
  const ImVec2 slicePos(12, 174 + volumeSize.y + 8),
      sliceSize(left, content - volumeSize.y - 8);
  const ImVec2 graphPos(left + 24, 174),
      graphSize(size.x - left - 36, content * 0.62f);
  const ImVec2 profilePos(graphPos.x, graphPos.y + graphSize.y + 30),
      profileSize(graphSize.x, std::max(40.f, content - graphSize.y - 30));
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
      auto &camera = terrainView_ ? terrainCamera_ : camera_;
      if (ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
        camera.yaw -= io.MouseDelta.x * 0.008f;
        camera.pitch =
            std::clamp(camera.pitch + io.MouseDelta.y * 0.008f, -1.4f, 1.4f);
      }
      camera.distance =
          std::clamp(camera.distance - io.MouseWheel * 0.3f, 3.5f, 10.f);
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

  panel("HU lesson controls", {12, size.y - 256}, {size.x - 24, 244});
  ImGui::Columns(3, "HU lesson columns", false);
  ImGui::SetColumnWidth(0, (size.x - 24) * 0.34f);
  ImGui::SetColumnWidth(1, (size.x - 24) * 0.36f);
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
    level_ = extractLevelSet(terrain_.mesh, terrain_.height(threshold_));
    lastThreshold_ = threshold_;
  }
  ImGui::Text("%u component(s) / %u voxels / %u isocontour(s)",
              state_.components, state_.voxels, level_.components);
  ImGui::TextDisabled("Lit: HU <= t | Dim: later | Gold: HU = t");
  if (ImGui::SmallButton("Reset graph view"))
    graphView_ = {};
  ImGui::SameLine();
  if (ImGui::SmallButton("Clear selection")) {
    selected_ = -1;
    volumeRenderer_.select(volume_, nullptr);
  }
  ImGui::NextColumn();
  const auto &step = huLessonStep(threshold_);
  ImGui::TextUnformatted("WHAT HAPPENS AT THIS t");
  ImGui::TextColored({1.f, 0.76f, 0.30f, 1.f}, "%s", step.title);
  ImGui::TextWrapped("%s", step.body);
  ImGui::PushStyleColor(ImGuiCol_Text, ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));
  ImGui::TextWrapped("Merge tree: HU <= t, so dark pockets fill first. Bright "
                     "structures (bone, contrast) are the mirror sweep HU >= t "
                     "(split tree).");
  ImGui::PopStyleColor();
  ImGui::NextColumn();
  ImGui::TextUnformatted("TORUS  ->  HU VOLUME");
  if (ImGui::BeginTable("HU dictionary", 2, ImGuiTableFlags_SizingStretchSame)) {
    const char *rows[][2] = {
        {"f = height y", "f = HU of a voxel"},
        {"plane y = t", "isosurface HU = t"},
        {"part below plane", "voxels HU <= t"},
        {"lowest point", "darkest voxel (A, B)"},
        {"arms meet", "pass at 60 HU"},
        {"top", "brightest: 90 HU rim"}};
    for (const auto &row : rows) {
      ImGui::TableNextRow();
      ImGui::TableNextColumn();
      ImGui::TextDisabled("%s", row[0]);
      ImGui::TableNextColumn();
      ImGui::TextUnformatted(row[1]);
    }
    ImGui::EndTable();
  }
  ImGui::Columns(1);
  ImGui::End();

  const auto vp = [&](ImVec2 p, ImVec2 s) {
    return Viewport{static_cast<int>(p.x * fw / size.x),
                    static_cast<int>((size.y - p.y - s.y) * fh / size.y),
                    std::max(1, static_cast<int>(s.x * fw / size.x)),
                    std::max(1, static_cast<int>(s.y * fh / size.y))};
  };
  if (terrainView_)
    graphRenderer_.drawSurface(vp(volumePos, volumeSize), terrainCamera_, level_,
                               terrain_.height(threshold_), true, true, true);
  else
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
  caption({12, 134}, terrainView_
                         ? "TERRAIN / slice z = 12, height = HU, gold plane = t"
                         : "VOLUME / only voxels with HU <= t");
  caption({12, 154}, terrainView_
                         ? "Valleys A (left) and B (right) flood as t rises"
                         : "Drag: rotate | Scroll: zoom");
  caption({graphPos.x, 134}, "COMPUTED MERGE TREE / vertical axis: HU (like height)");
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

  // 1D profile on the same HU axis as the tree: two valleys and a pass.
  caption({profilePos.x, profilePos.y - 22},
          "HU ALONG THE LINE A -> B (slice z = 12) / water = HU <= t");
  auto *draw = ImGui::GetBackgroundDrawList();
  const ImVec2 p0 = profilePos, p1(profilePos.x + profileSize.x,
                                   profilePos.y + profileSize.y);
  draw->AddRectFilled(p0, p1, IM_COL32(14, 20, 27, 255));
  const auto at = [&](float x, float hu) {
    return ImVec2(p0.x + 8 + x / float(profile_.size() - 1) * (profileSize.x - 16),
                  p1.y - 6 - (hu - 19) / (90 - 19) * (profileSize.y - 12));
  };
  for (unsigned x = 0; x < profile_.size(); ++x)
    if (profile_[x] <= threshold_) {
      const float half = 0.5f;
      draw->AddRectFilled(at(x - half, threshold_), at(x + half, profile_[x]),
                          IM_COL32(64, 170, 230, 120));
    }
  for (unsigned x = 0; x + 1 < profile_.size(); ++x)
    draw->AddLine(at(x, profile_[x]), at(x + 1, profile_[x + 1]),
                  IM_COL32(215, 225, 235, 255), 2);
  draw->AddLine(at(0, threshold_), at(profile_.size() - 1, threshold_),
                IM_COL32(255, 194, 77, 255), 1.5f);
  const auto mark = [&](unsigned x, const char *label) {
    const auto p = at(x, profile_[x]);
    draw->AddCircleFilled(p, 4, IM_COL32(255, 194, 77, 255));
    draw->AddText({p.x - ImGui::CalcTextSize(label).x * 0.5f, p.y + 6},
                  IM_COL32(210, 225, 235, 255), label);
  };
  mark(14, "A 20");
  mark(34, "B 25");
  const auto pass = at(24, profile_[24]);
  draw->AddCircleFilled(pass, 4, IM_COL32(255, 194, 77, 255));
  draw->AddText({pass.x - ImGui::CalcTextSize("pass 60").x * 0.5f, pass.y - 20},
                IM_COL32(210, 225, 235, 255), "pass 60");
  return destination;
}
} // namespace topology
