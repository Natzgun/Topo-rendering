#include "topology/app/Application.hpp"
#include <imgui.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace topology {
namespace {
constexpr ImGuiWindowFlags panelFlags = ImGuiWindowFlags_NoDecoration |
                                        ImGuiWindowFlags_NoMove |
                                        ImGuiWindowFlags_NoSavedSettings;
const ImVec4 accent(0.34f, 0.89f, 0.80f, 1);
const ImVec4 amber(1, 0.76f, 0.3f, 1);

void panel(const char *id, float x, float y, float width, float height) {
  ImGui::SetNextWindowPos({x, y});
  ImGui::SetNextWindowSize({width, height});
  ImGui::Begin(id, nullptr, panelFlags);
}
} // namespace

Application::Application(RunOptions options)
    : options_(std::move(options)),
      window_(options_.smokeTest || options_.frames > 0),
      gui_(window_.handle()), shape_(options_.shape),
      mapperMode_(options_.mapper) {
  contourMode_ = options_.contour;
  medicalMode_ = options_.medical;
  intensityMode_ = options_.intensityExample;
  if (intensityMode_)
    intensity_ = std::make_unique<IntensityView>(options_.huThreshold);
  if (medicalMode_)
    medical_ = std::make_unique<MedicalView>(
        options_.ctDirectory, options_.organ, options_.field,
        options_.medicalMode, options_.selectedNode, options_.fullCT, options_.roiMarginMm,
        options_.includeRelatedLabels,
        options_.ctAnalyze || options_.ctContinuousMeasures || (options_.frames > 0 && !options_.ctPreview),
        options_.ctContinuousMeasures, options_.ctCase, options_.ctFile, options_.analysisField);
  if (medical_) medical_->scheduleNavigation(options_.selectSuggestion, options_.exportSubtree);
  if (!options_.basin.image.empty())
    basin_ = std::make_unique<BasinView>(options_.basin, options_.frames > 0);
  else
    rebuildSurface();
}

void Application::rebuildSurface() {
  const unsigned resolution = static_cast<unsigned>((quality_ + 1) * 64);
  mesh_ = makeSurface(shape_)->triangulate(resolution);
  reebGraph_ = analyticReebGraph(shape_);
  if (reebGraph_.cycleRank() != 0)
    contourMode_ = false;
  camera_ = Camera{};
  if (shape_ == Shape::HorizontalTorus)
    camera_.pitch = 0.68f;
  rebuildMapper();
  lastHeight_ = -1000;
}

void Application::rebuildMapper() {
  mapperGraph_ = MapperBuilder{}.build(mesh_, mapperParameters_);
  selectNode(-1);
}

void Application::selectNode(int node) {
  selected_ = node;
  const std::vector<unsigned> *members = nullptr;
  if (mapperMode_ && node >= 0)
    members = &mapperGraph_.nodes.at(node).members;
  renderer_.setSurface(mesh_, members);
}

void Application::drawHeader(float width) {
  panel("Header", 12, 12, width - 24, 108);
  ImGui::TextColored(accent, "TOPOLOGY LAB");
  ImGui::SameLine();
  if (ImGui::Button("CT organs")) {
    medicalMode_ = true;
    if (!medical_)
      medical_ = std::make_unique<MedicalView>(
          options_.ctDirectory, options_.organ, options_.field,
          options_.medicalMode, options_.selectedNode, options_.fullCT, options_.roiMarginMm,
          options_.includeRelatedLabels,
          options_.ctAnalyze || options_.ctContinuousMeasures || (options_.frames > 0 && !options_.ctPreview),
          options_.ctContinuousMeasures, options_.ctCase, options_.ctFile, options_.analysisField);
  }
  ImGui::SameLine(width - 330);
  ImGui::Text("Scalar field:  f(x, y, z) = y");
  ImGui::Separator();
  ImGui::AlignTextToFramePadding();
  ImGui::TextUnformatted("Example");
  ImGui::SameLine();
  int shapeIndex = static_cast<int>(shape_);
  ImGui::SetNextItemWidth(200);
  if (ImGui::Combo("##shape", &shapeIndex,
                   "Vertical torus\0Sphere\0Horizontal torus\0Branched "
                   "torus\0Twin peaks\0HU pockets (volume)\0")) {
    if (shapeIndex == 5) {
      intensityMode_ = true;
      playing_ = false;
      if (!intensity_)
        intensity_ = std::make_unique<IntensityView>(options_.huThreshold);
    } else {
      shape_ = static_cast<Shape>(shapeIndex);
      rebuildSurface();
    }
  }
  ImGui::SameLine(300);
  if (ImGui::RadioButton("Reeb graph", !mapperMode_ && !contourMode_)) {
    mapperMode_ = false;
    contourMode_ = false;
    selectNode(-1);
  }
  ImGui::SameLine();
  if (ImGui::RadioButton("Mapper", mapperMode_)) {
    mapperMode_ = true;
    contourMode_ = false;
    selectNode(-1);
  }
  ImGui::SameLine();
  ImGui::BeginDisabled(reebGraph_.cycleRank() != 0);
  if (ImGui::RadioButton("Contour tree", contourMode_)) {
    mapperMode_ = false;
    contourMode_ = true;
    selectNode(-1);
  }
  ImGui::EndDisabled();
  ImGui::End();
}

void Application::drawPanelTitles(float width) {
  const float leftWidth = (width - 36) * 0.55f;
  panel("Surface title", 12, 128, leftWidth, 65);
  ImGui::TextColored(accent, "01  /  SURFACE");
  ImGui::TextDisabled("Drag: orbit | Scroll: zoom | Gold: cut");
  ImGui::End();
  panel("Graph title", 24 + leftWidth, 128, width - 36 - leftWidth, 65);
  ImGui::TextColored(accent, mapperMode_    ? "02  /  MAPPER"
                             : contourMode_ ? "02  /  CONTOUR TREE (REF)"
                                            : "02  /  REEB GRAPH (REF)");
  ImGui::TextDisabled("%zu nodes / %zu edges / %d cycle(s)",
                      graph().nodes.size(), graph().edges.size(),
                      graph().cycleRank());
  ImGui::End();
}

void Application::drawControls(float width, float windowHeight) {
  panel("Controls", 12, windowHeight - 252, width - 24, 240);
  ImGui::Columns(2, "Control columns", false);
  ImGui::TextColored(accent, "HEIGHT SWEEP");
  ImGui::SameLine();
  ImGui::Text("y = %+.3f", height());
  ImGui::SameLine();
  bool critical = false;
  for (float value : criticalHeights(shape_))
    if (std::abs(height() - value) <
        (mesh_.maxHeight - mesh_.minHeight) * 0.002f)
      critical = true;
  if (critical)
    ImGui::TextColored(amber, "Critical level");
  else
    ImGui::TextColored(amber, "%u component(s)", level_.components);
  ImGui::SetNextItemWidth(-12);
  if (ImGui::SliderFloat("##height", &sweep_, 0, 1,
                         "Height: %.3f (normalized)"))
    playing_ = false;
  if (ImGui::Button(playing_ ? "Pause" : "Play", {76, 0})) {
    if (sweep_ >= 1)
      sweep_ = 0;
    playing_ = !playing_;
  }
  ImGui::SameLine();
  if (ImGui::Button("Reset")) {
    sweep_ = 0;
    playing_ = false;
  }
  ImGui::SameLine();
  if (ImGui::Button("Next event")) {
    playing_ = false;
    for (float value : criticalHeights(shape_)) {
      const float t =
          (value - mesh_.minHeight) / (mesh_.maxHeight - mesh_.minHeight);
      if (t > sweep_ + 0.001f) {
        sweep_ = std::clamp(t, 0.0f, 1.0f);
        break;
      }
    }
  }
  ImGui::SameLine();
  ImGui::SetNextItemWidth(80);
  ImGui::SliderFloat("Speed", &speed_, 0.02f, 0.4f, "%.2f /s");
  ImGui::Checkbox("Slice plane", &showPlane_);
  ImGui::SameLine();
  ImGui::Checkbox("Wireframe", &wireframe_);
  ImGui::SameLine();
  ImGui::Checkbox("Dim future", &dimSurface_);
  ImGui::Checkbox("Progressive graph", &progressive_);
  ImGui::SameLine();
  if (ImGui::Button("Reset camera")) {
    camera_ = Camera{};
    if (shape_ == Shape::HorizontalTorus)
      camera_.pitch = 0.68f;
  }
  ImGui::TextDisabled("Space: play/pause | R: reset | Esc: close");

  ImGui::NextColumn();
  if (mapperMode_) {
    ImGui::TextColored(accent, "COVER > COMPONENTS > SHARED VERTICES");
    bool changed = false;
    ImGui::SetNextItemWidth(135);
    changed |=
        ImGui::SliderInt("Intervals", &mapperParameters_.intervals, 4, 32);
    ImGui::SameLine();
    ImGui::SetNextItemWidth(125);
    changed |= ImGui::SliderFloat("Overlap", &mapperParameters_.overlap, 0.10f,
                                  0.49f, "%.2f");
    if (changed)
      rebuildMapper();
    ImGui::SetNextItemWidth(165);
    if (ImGui::Combo("Mesh density", &quality_,
                     "Coarse (64)\0Standard (128)\0Fine (192)\0"))
      rebuildSurface();
    if (selected_ >= 0) {
      const auto &node = graph().nodes[selected_];
      ImGui::TextColored(amber, "Node %d: %zu vertices | interval %d",
                         selected_, node.members.size(), node.interval + 1);
      ImGui::Text("Cover range: [%+.3f, %+.3f]", node.lower, node.upper);
      ImGui::SameLine();
      if (ImGui::SmallButton("Clear"))
        selectNode(-1);
    } else {
      ImGui::TextWrapped(
          "Each node is a connected cluster inside a height interval. An edge "
          "means two clusters share sampled vertices.");
    }
    ImGui::TextWrapped("Gold centers: intervals containing the sweep height. "
                       "Sampling and cover choices can change the graph.");
    if (graph().componentCount() > 1)
      ImGui::TextColored(
          amber, "%u graph components: try more overlap or a denser mesh.",
          graph().componentCount());
  } else {
    ImGui::TextColored(accent, "LEVEL SETS > CONNECTED COMPONENTS > GRAPH");
    if (shape_ == Shape::VerticalTorus) {
      ImGui::TextWrapped("A regular horizontal cut has one loop near the "
                         "bottom, two through the hole, then one near the top. "
                         "The split and merge create a cycle.");
      ImGui::TextDisabled("Critical heights: -1.73, -0.77, +0.77, +1.73");
    } else if (shape_ == Shape::Sphere) {
      ImGui::TextWrapped(
          "Every regular horizontal cut is one circle. Collapsing each circle "
          "gives an interval, from the bottom minimum to the top maximum.");
    } else if (shape_ == Shape::TwinPeaks) {
      ImGui::TextWrapped(
          "One loop splits into two above the saddle. This deformed sphere has "
          "no handle: its Reeb graph is a contour tree with two upper leaves.");
    } else if (shape_ == Shape::HorizontalTorus) {
      ImGui::TextWrapped(
          "A regular cut gives two concentric circles. The minimum and maximum "
          "are entire critical circles (Morse-Bott). Its Reeb graph is a cycle "
          "without tails.");
    } else {
      ImGui::TextWrapped(
          "An upright handle first splits one loop into two and merges back "
          "into one. Higher up, a side peak branches off; the main branch then "
          "splits toward two upper peaks.");
    }
    ImGui::Spacing();
    if (shape_ == Shape::BranchedTorus)
      ImGui::TextWrapped(
          "Reference graph for this fixed procedural surface; branch heights "
          "are approximate. Gold contours are measured on the triangle mesh.");
    else
      ImGui::TextWrapped("This graph is known analytically for the selected "
                         "smooth surface. The gold contours are intersections "
                         "with its triangulated approximation.");
    ImGui::TextDisabled("Orbit preserves f(x,y,z) = y.");
  }
  ImGui::Columns(1);
  ImGui::End();
}

void Application::handleInput() {
  const auto &io = ImGui::GetIO();
  if (!io.WantCaptureKeyboard) {
    if (ImGui::IsKeyPressed(ImGuiKey_Space)) {
      if (sweep_ >= 1)
        sweep_ = 0;
      playing_ = !playing_;
    }
    if (ImGui::IsKeyPressed(ImGuiKey_R)) {
      sweep_ = 0;
      playing_ = false;
    }
    if (ImGui::IsKeyPressed(ImGuiKey_Escape))
      glfwSetWindowShouldClose(window_.handle(), true);
  }
  if (io.WantCaptureMouse)
    return;
  const auto inside = [&](Rect rect) {
    return io.MousePos.x >= rect.x && io.MousePos.x <= rect.x + rect.width &&
           io.MousePos.y >= rect.y && io.MousePos.y <= rect.y + rect.height;
  };
  if (inside(surfaceRect_)) {
    if (ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
      camera_.yaw -= io.MouseDelta.x * 0.008f;
      camera_.pitch =
          std::clamp(camera_.pitch + io.MouseDelta.y * 0.008f, -1.4f, 1.4f);
    }
    camera_.distance =
        std::clamp(camera_.distance - io.MouseWheel * 0.35f, 3.8f, 12.0f);
  }
  if (mapperMode_ && inside(graphRect_) &&
      ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
    const auto point = Renderer::graphPosition(
        {io.MousePos.x - graphRect_.x, io.MousePos.y - graphRect_.y},
        {graphRect_.width, graphRect_.height}, mesh_.minHeight,
        mesh_.maxHeight);
    const glm::vec2 worldPerPixel(2.7f / graphRect_.width,
                                  (mesh_.maxHeight - mesh_.minHeight) * 1.26f /
                                      graphRect_.height);
    int nearest = -1;
    float distance = 18;
    for (unsigned i = 0; i < graph().nodes.size(); ++i) {
      const float d =
          glm::length((graph().nodes[i].position - point) / worldPerPixel);
      if (d < distance) {
        distance = d;
        nearest = static_cast<int>(i);
      }
    }
    selectNode(nearest);
  }
}

void Application::drawGraphLabels() {
  auto *drawList = ImGui::GetForegroundDrawList();
  const auto pixel = [&](glm::vec2 p) {
    const float range = mesh_.maxHeight - mesh_.minHeight;
    return ImVec2(graphRect_.x + (p.x + 1.35f) / 2.7f * graphRect_.width,
                  graphRect_.y + (mesh_.maxHeight + range * 0.13f - p.y) /
                                     (range * 1.26f) * graphRect_.height);
  };
  if (!mapperMode_) {
    for (const auto &node : graph().nodes) {
      auto p = pixel(node.position);
      p.x += 15;
      p.y -= 8;
      p.x = std::clamp(p.x, graphRect_.x + 8,
                       graphRect_.x + graphRect_.width -
                           ImGui::CalcTextSize(node.label.c_str()).x - 8);
      drawList->AddText(p, IM_COL32(180, 198, 214, 255), node.label.c_str());
    }
  }
  drawList->AddText({graphRect_.x + 14, graphRect_.y + 12},
                    IM_COL32(140, 164, 182, 255),
                    mapperMode_ ? "Height / overlapping cover" : "y = height");
}

void Application::updateLevelSet() {
  if (height() != lastHeight_) {
    level_ = extractLevelSet(mesh_, height());
    lastHeight_ = height();
  }
}

Viewport Application::viewport(Rect rect, int framebufferWidth,
                               int framebufferHeight) const {
  const auto size = ImGui::GetIO().DisplaySize;
  const float sx = framebufferWidth / size.x, sy = framebufferHeight / size.y;
  return {static_cast<int>(rect.x * sx),
          static_cast<int>((size.y - rect.y - rect.height) * sy),
          std::max(1, static_cast<int>(rect.width * sx)),
          std::max(1, static_cast<int>(rect.height * sy))};
}

void Application::capture(const std::string &path, int width,
                          int height) const {
  std::vector<unsigned char> pixels(static_cast<std::size_t>(width) * height *
                                    3);
  glPixelStorei(GL_PACK_ALIGNMENT, 1);
  glReadPixels(0, 0, width, height, GL_RGB, GL_UNSIGNED_BYTE, pixels.data());
  std::ofstream output(path, std::ios::binary);
  if (!output)
    throw std::runtime_error("Cannot write screenshot: " + path);
  output << "P6\n" << width << ' ' << height << "\n255\n";
  for (int row = height - 1; row >= 0; --row)
    output.write(reinterpret_cast<const char *>(
                     pixels.data() + static_cast<std::size_t>(row) * width * 3),
                 width * 3);
  if (!output)
    throw std::runtime_error("Failed writing screenshot: " + path);
}

int Application::run() {
  std::cout << "OpenGL " << glGetString(GL_VERSION) << " | " << glGetString(GL_RENDERER) << "\n";
  double previous = glfwGetTime();
  int frame = 0;
  const int frameLimit = options_.smokeTest ? 40 : options_.frames;
  while (!glfwWindowShouldClose(window_.handle())) {
    glfwPollEvents();
    int framebufferWidth, framebufferHeight;
    glfwGetFramebufferSize(window_.handle(), &framebufferWidth,
                           &framebufferHeight);
    if (framebufferWidth == 0 || framebufferHeight == 0) {
      glfwWaitEventsTimeout(0.1);
      continue;
    }
    const double now = glfwGetTime();
    const float elapsed = static_cast<float>(std::min(now - previous, 0.1));
    previous = now;
    if (options_.smokeTest) {
      const Shape next = static_cast<Shape>(frame / 8);
      mapperMode_ = (frame / 4) % 2 != 0;
      if (next != shape_) {
        shape_ = next;
        rebuildSurface();
      }
      sweep_ = 0.15f + 0.23f * (frame % 4);
      if (mapperMode_)
        selectNode(0);
      else
        selectNode(-1);
      wireframe_ = frame % 2 != 0;
    } else if (playing_) {
      sweep_ = std::min(1.0f, sweep_ + elapsed * speed_);
      if (sweep_ >= 1)
        playing_ = false;
    }
    gui_.beginFrame();
    if (basin_) {
      glViewport(0, 0, framebufferWidth, framebufferHeight);
      glDisable(GL_SCISSOR_TEST);
      glClearColor(0.035f, 0.047f, 0.067f, 1);
      glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
      basin_->frame();
      if (ImGui::IsKeyPressed(ImGuiKey_Escape)) glfwSetWindowShouldClose(window_.handle(), true);
      gui_.render();
      if (basin_->ready()) ++frame;
      if (frameLimit && !basin_->error().empty()) throw std::runtime_error(basin_->error());
      if (!options_.screenshot.empty() && basin_->ready() && (!frameLimit || frame == frameLimit)) {
        capture(options_.screenshot, framebufferWidth, framebufferHeight);
        options_.screenshot.clear();
      }
      if (const auto error = glGetError(); error != GL_NO_ERROR)
        throw std::runtime_error("Basin view OpenGL error: " + std::to_string(error));
      glfwSwapBuffers(window_.handle());
      if (frameLimit && frame >= frameLimit) break;
      continue;
    }
    if (intensityMode_) {
      glViewport(0, 0, framebufferWidth, framebufferHeight);
      glDisable(GL_SCISSOR_TEST);
      glClearColor(0.035f, 0.047f, 0.067f, 1);
      glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
      const int destination =
          intensity_->frame(framebufferWidth, framebufferHeight);
      if (destination >= 0 && destination < 5) {
        intensityMode_ = false;
        shape_ = static_cast<Shape>(destination);
        rebuildSurface();
      } else if (destination == 6) {
        intensityMode_ = false;
        medicalMode_ = true;
        if (!medical_)
          medical_ = std::make_unique<MedicalView>(
              options_.ctDirectory, options_.organ, options_.field,
              options_.medicalMode, options_.selectedNode, options_.fullCT, options_.roiMarginMm,
              options_.includeRelatedLabels,
              options_.ctAnalyze || options_.ctContinuousMeasures || (options_.frames > 0 && !options_.ctPreview),
              options_.ctContinuousMeasures, options_.ctCase, options_.ctFile, options_.analysisField);
      }
      if (ImGui::IsKeyPressed(ImGuiKey_Escape))
        glfwSetWindowShouldClose(window_.handle(), true);
      gui_.render();
      ++frame;
      if (!options_.screenshot.empty() &&
          (frameLimit == 0 || frame == frameLimit)) {
        capture(options_.screenshot, framebufferWidth, framebufferHeight);
        options_.screenshot.clear();
      }
      if (const GLenum error = glGetError(); error != GL_NO_ERROR)
        throw std::runtime_error("HU example OpenGL error: " +
                                 std::to_string(error));
      glfwSwapBuffers(window_.handle());
      if (frameLimit > 0 && frame >= frameLimit)
        break;
      continue;
    }
    if (medicalMode_) {
      glViewport(0, 0, framebufferWidth, framebufferHeight);
      glDisable(GL_SCISSOR_TEST);
      glClearColor(0.035f, 0.047f, 0.067f, 1);
      glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
      if (medical_->frame(framebufferWidth, framebufferHeight))
        medicalMode_ = false;
      if (ImGui::IsKeyPressed(ImGuiKey_Escape) && !medical_->capturesEscape())
        glfwSetWindowShouldClose(window_.handle(), true);
      gui_.render();
      if (medical_->ready())
        ++frame;
      if (options_.frames > 0 && !medical_->error().empty())
        throw std::runtime_error(medical_->error());
      if (!options_.screenshot.empty() && medical_->ready() &&
          (frameLimit == 0 || frame == frameLimit)) {
        capture(options_.screenshot, framebufferWidth, framebufferHeight);
        options_.screenshot.clear();
      }
      if (const GLenum error = glGetError(); error != GL_NO_ERROR)
        throw std::runtime_error("CT OpenGL error: " + std::to_string(error));
      glfwSwapBuffers(window_.handle());
      if (frameLimit > 0 && frame >= frameLimit)
        break;
      continue;
    }
    const auto size = ImGui::GetIO().DisplaySize;
    const float leftWidth = (size.x - 36) * 0.55f;
    surfaceRect_ = {12, 193, leftWidth, std::max(1.0f, size.y - 457)};
    graphRect_ = {24 + leftWidth, 193, size.x - 36 - leftWidth,
                  surfaceRect_.height};
    drawHeader(size.x);
    handleInput();
    updateLevelSet();
    drawControls(size.x, size.y);
    updateLevelSet();
    drawPanelTitles(size.x);

    glViewport(0, 0, framebufferWidth, framebufferHeight);
    glDisable(GL_SCISSOR_TEST);
    glClearColor(0.035f, 0.047f, 0.067f, 1);
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
    renderer_.drawSurface(
        viewport(surfaceRect_, framebufferWidth, framebufferHeight), camera_,
        level_, height(), showPlane_, wireframe_, dimSurface_);
    renderer_.drawGraph(
        viewport(graphRect_, framebufferWidth, framebufferHeight), graph(),
        mesh_.minHeight, mesh_.maxHeight, height(), progressive_, selected_,
        mapperMode_);
    drawGraphLabels();
    gui_.render();
    ++frame;
    if (!options_.screenshot.empty() &&
        (frameLimit == 0 || frame == frameLimit)) {
      capture(options_.screenshot, framebufferWidth, framebufferHeight);
      options_.screenshot.clear();
    }
    if (const GLenum error = glGetError(); error != GL_NO_ERROR)
      throw std::runtime_error("OpenGL error: " + std::to_string(error));
    glfwSwapBuffers(window_.handle());
    if (frameLimit > 0 && frame >= frameLimit)
      break;
  }
  if (options_.smokeTest)
    std::cout << "Smoke test passed: 5 surfaces, 2 graph modes, 40 rendered "
                 "frames.\n";
  return 0;
}
} // namespace topology
