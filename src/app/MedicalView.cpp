#include "topology/app/MedicalView.hpp"
#include "topology/topology/GraphLayout.hpp"
#include <imgui.h>
#include <algorithm>
#include <cmath>
#include <chrono>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <cstdio>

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
                         int selected)
    : directory_(std::move(directory)), label_(organ), field_(field),
      mode_(mode), initialSelection_(selected) {
  camera_.distance = 5.0f;
  graphCamera_.distance = 5.3f;
  if (field_ == 0)
    anatomicalAppearance();
  request();
}
void MedicalView::request() {
  if (pending_.valid())
    return;
  error_.clear();
  loaded_ = false;
  selected_ = -1;
  const auto directory = directory_;
  const auto source = source_;
  const int label = label_, field = field_, mode = mode_,
            intervals = intervals_;
  const float overlap = overlap_;
  pending_ = std::async(std::launch::async, [=] {
    Result result;
    result.source =
        source ? source
               : std::make_shared<MedicalVolume>(loadMedicalVolume(directory));
    const auto start = std::chrono::steady_clock::now();
    result.organ =
        cropOrgan(*result.source, label, static_cast<ScalarField>(field));
    if (mode == 0)
      result.graph = volumeMapper(result.organ, intervals, overlap);
    else if (mode == 1 || mode == 2)
      result.graph = volumeMergeTree(result.organ, mode == 2);
    else if (mode == 3)
      result.graph = volumeBandGraph(result.organ, intervals);
    else {
      try {
        result.segmentation =
            std::make_shared<ContourSegmentation>(volumeContourSegmentation(
                result.organ, static_cast<ScalarField>(field), true));
        result.branches =
            std::make_shared<ContourBranches>(result.segmentation->graph);
        result.graph = result.segmentation->graph;
      } catch (const std::runtime_error &error) {
        result.error = error.what();
        return result;
      }
    }
    if (mode == 4)
      for (const auto &node : result.graph.nodes) {
        result.organ.minimum = std::min(result.organ.minimum, node.position.y);
        result.organ.maximum = std::max(result.organ.maximum, node.position.y);
      }
    const auto positions = graphLayout2D(result.graph, mode == 2);
    for (unsigned i = 0; i < positions.size(); ++i)
      result.graph.nodes[i].position = positions[i];
    for (auto &edge : result.graph.edges)
      edge.path = {result.graph.nodes[edge.from].position,
                   result.graph.nodes[edge.to].position};
    std::cout << "CT " << organName(label) << " / "
              << (field == 0 ? "HU" : "superior mm") << " / mode " << mode
              << ": " << result.organ.count << " voxels, "
              << result.graph.nodes.size() << " nodes, "
              << result.graph.edges.size() << " edges, "
              << result.graph.componentCount() << " components, "
              << result.graph.cycleRank() << " cycles; "
              << std::chrono::duration<double, std::milli>(
                     std::chrono::steady_clock::now() - start)
                     .count()
              << " ms\n";
    return result;
  });
  computeMs_ = ImGui::GetCurrentContext() ? ImGui::GetTime() : 0;
}

void MedicalView::receiveResult() {
  if (!pending_.valid() ||
      pending_.wait_for(std::chrono::seconds(0)) != std::future_status::ready)
    return;
  try {
    auto result = pending_.get();
    source_ = std::move(result.source);
    if (!result.error.empty())
      throw std::runtime_error(result.error);
    organ_ = std::move(result.organ);
    graph_ = std::move(result.graph);
    segmentation_ = std::move(result.segmentation);
    branches_ = std::move(result.branches);
    branchTransfer_.reset();
    selectedBranch_ = -1;
    graphView_ = {};
    graphComponents_ = graph_.componentCount();
    graphCycles_ = static_cast<int>(graph_.edges.size()) -
                   static_cast<int>(graph_.nodes.size()) + graphComponents_;
    volumeRenderer_.upload(organ_);
    if (branches_) {
      branchTransfer_ = std::make_unique<BranchTransfer>(*branches_);
      persistence_ = 0;
      std::vector<float> priorities;
      unsigned roots = 0;
      for (const auto &b : branches_->branches)
        if (b.parent < 0)
          ++roots;
        else
          priorities.push_back(b.persistence);
      const size_t budget = roots < 64 ? 64 - roots : 0;
      if (priorities.size() > budget) {
        std::nth_element(priorities.begin(), priorities.begin() + budget,
                         priorities.end(), std::greater<float>());
        persistence_ = std::nextafter(priorities[budget],
                                      std::numeric_limits<float>::infinity());
      }
      branchTransfer_->representative =
          branches_->representatives(persistence_);
      volumeRenderer_.topology(*segmentation_, *branches_);
      volumeRenderer_.branchTransfer(*segmentation_, *branches_,
                                     *branchTransfer_);
      topologyCenter_ =
          field_ == 0 ? center_ : (organ_.maximum + organ_.minimum) * 0.5f;
      topologyWidth_ = field_ == 0
                           ? width_
                           : std::max(1.f, organ_.maximum - organ_.minimum);
    }
    loaded_ = true;
    slice_ = organ_.dimensions.z / 2;
    filterGraph();
    if (initialSelection_ >= 0) {
      if (initialSelection_ >= static_cast<int>(visible_.nodes.size()))
        throw std::runtime_error("Selected node is outside the visible graph");
      select(initialSelection_);
      initialSelection_ = -1;
    }
    computeMs_ = (ImGui::GetTime() - computeMs_) * 1000;
  } catch (const std::exception &e) {
    error_ = e.what();
    loaded_ = false;
  }
}

void MedicalView::anatomicalAppearance() {
  transfer_ = TransferFunction::softTissue();
  renderSettings_ = VolumeRenderSettings::anatomical();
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
  ImGui::EndDisabled();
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
              mode_ == 4 ? "tetrahedral PL" : "6-neighbor");
  ImGui::SetNextItemWidth(110);
  ImGui::BeginDisabled(bool(branches_));
  if (ImGui::SliderInt("Display min. voxels", &minimumSize_, 0, 512))
    filterGraph();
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
    ImGui::TextDisabled("Click a node to inspect its CT region.");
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
  const bool plDisplay = branches_ && topologyRendering_;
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
    renderSettings_ = VolumeRenderSettings{};
  ImGui::TextDisabled("Illustrative appearance, not tissue identification.");
  ImGui::Checkbox("Gradient lighting", &renderSettings_.shading);
  ImGui::BeginDisabled(!renderSettings_.shading);
  ImGui::Checkbox("Smooth lighting normals", &renderSettings_.smoothNormals);
  if (renderSettings_.smoothNormals)
    ImGui::SliderFloat("Normal radius", &renderSettings_.normalRadiusMm,
                       0.25f, 5.f, "%.2f mm");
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
  bool fine = renderSettings_.stepVoxels < 0.5f;
  if (ImGui::Checkbox("Fine sampling (slower)", &fine))
    renderSettings_.stepVoxels = fine ? 0.25f : 0.5f;
  ImGui::TextDisabled(
      "Display only; native CT, topology and ROI stay unchanged.");
  ImGui::TextDisabled("Jitter reduces coherent bands but may add fine grain.");
  ImGui::TextDisabled("Shadows are approximate; compare with unlit CT views.");
  ImGui::EndPopup();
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
  receiveResult();
  const auto &io = ImGui::GetIO();
  const auto size = io.DisplaySize;
  const bool busy = pending_.valid();
  bool back = false;
  panel("CT header", {12, 12}, {size.x - 24, 150});
  if (ImGui::Button("Teaching surfaces"))
    back = true;
  ImGui::SameLine();
  ImGui::TextUnformatted("CT LAB / native organ voxels");
  ImGui::BeginDisabled(busy);
  ImGui::SetNextItemWidth(200);
  if (ImGui::BeginCombo("Organ", organName(label_))) {
    if (source_)
      for (int label : source_->organs)
        if (ImGui::Selectable(organName(label), label_ == label)) {
          label_ = label;
          request();
        }
    ImGui::EndCombo();
  }
  ImGui::SameLine();
  ImGui::SetNextItemWidth(260);
  if (ImGui::Combo("Field", &field_,
                   "CT intensity (HU)\0Superior height (mm)\0"))
    request();
  ImGui::SetNextItemWidth(270);
  if (ImGui::Combo(
          "Graph", &mode_,
          "Mapper\0Merge tree (sublevels)\0Split tree (superlevels)\0Reeb "
          "preview (band adjacency)\0Contour tree (PL)\0"))
    request();
  ImGui::BeginDisabled(mode_ == 1 || mode_ == 2 || mode_ == 4);
  ImGui::SameLine();
  ImGui::SetNextItemWidth(100);
  ImGui::SliderInt("Bands", &intervals_, 4, 64);
  ImGui::SameLine();
  ImGui::SetNextItemWidth(100);
  ImGui::SliderFloat("Overlap", &overlap_, 0.1f, 0.49f, "%.2f");
  ImGui::EndDisabled();
  ImGui::SameLine();
  if (ImGui::Button("Recompute"))
    request();
  ImGui::EndDisabled();
  if (busy)
    ImGui::TextUnformatted("Computing on a worker thread...");
  else if (!error_.empty()) {
    ImGui::TextWrapped("%s", error_.c_str());
    if (ImGui::Button("Retry"))
      request();
  } else if (loaded_)
    ImGui::Text("%u organ voxels | %zu nodes | %zu edges | %d cycles | %.0f ms",
                organ_.count, graph_.nodes.size(), graph_.edges.size(),
                graphCycles_, computeMs_);
  ImGui::End();
  if (!loaded_ || pending_.valid())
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
  volumeRenderer_.topologyEnabled(branches_ && topologyRendering_);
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
    if (branches_ && topologyRendering_ &&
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
            inSlice ? slice_ : -1, renderSettings_,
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
      branches_ && topologyRendering_ ? topologyCenter_ : center_,
      branches_ && topologyRendering_ ? topologyWidth_ : width_, opacity_,
      threshold, bandWidth, band_, -1, false, renderSettings_);
  volumeRenderer_.draw(vp(slicePos, sliceSize), camera_, center_, width_,
                       opacity_, threshold, bandWidth, band_, slice_);
  if (graph3D_)
    graphRenderer_.drawGraph3D(vp(graphPos, graphSize), visible_,
                               graphPositions_, graphCamera_, organ_.minimum,
                               organ_.maximum, threshold, selected_);
  else
    graphRenderer_.drawGraph(vp(graphPos, graphSize), visible_, organ_.minimum,
                             organ_.maximum, threshold, false, selected_,
                             mode_ == 0, graphView_);
  auto *text = ImGui::GetForegroundDrawList();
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
                         ? "PL branch DVR / right-click: select"
                         : "DVR / drag to orbit");
  caption({volumePos.x, volumePos.y + volumeSize.y - 26},
          "Research only / not validated for surgical planning");
  if (branches_ && topologyRendering_ && selectedBranch_ >= 0 &&
      (renderSettings_.revealFocus || renderSettings_.contextOpacity < 1.f))
    caption({volumePos.x, volumePos.y + 24},
            "Focus transparency active / anatomy unchanged");
  caption(slicePos, "Native CT slice / scroll to browse");
  caption(graphTitlePos, mode_ == 0   ? "MAPPER / HU or height"
                         : mode_ == 1 ? "MERGE FOREST / sublevels"
                         : mode_ == 2 ? "SPLIT FOREST / superlevels"
                         : mode_ == 3 ? "REEB PREVIEW / finite bands"
                                      : "CONTOUR FOREST / tetrahedral PL");
  char bounds[120];
  std::snprintf(bounds, sizeof(bounds), "%.1f .. %.1f %s | %u components",
                organ_.minimum, organ_.maximum, field_ == 0 ? "HU" : "mm",
                graphComponents_);
  caption({graphTitlePos.x, graphTitlePos.y + 22}, bounds);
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
