#include "topology/app/Gui.hpp"
#include "topology/app/MedicalView.hpp"
#include "topology/graphics/Window.hpp"
#include <imgui.h>
#include <imgui_internal.h>
#include <chrono>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool value, const char *message) {
  if (!value) throw std::runtime_error(message);
}

void sliceRegionTests() {
  using namespace topology;
  for (float aspect : {.4f, 1.f, 2.5f})
    for (int y = 0; y < 7; ++y) for (int x = 0; x < 9; ++x) {
      const auto uv = sliceScreenUv((glm::vec2(x, y) + .5f) / glm::vec2(9, 7), aspect);
      require(sliceNativeSample(uv, {9, 7}, aspect) == glm::ivec2(x, y),
              "Slice region mapping lost anisotropic native sample coordinates");
    }
  require(!sliceNativeSample({0, .5f}, {9, 7}, 2.5f), "Letterbox accepted as CT sample");
  require(sliceNativeSample({0, .5f}, {9, 7}, 2.5f, true)->x == 0,
          "Dragging outside CT did not clamp to boundary");
  require(sliceNativeSample({-1e30f, 1e30f}, {9, 7}, 2.5f, true) == glm::ivec2(0, 6),
          "Mouse-outside-window sentinel overflowed native slice coordinates");
  const SliceRegion region{{1, 2, 3}, {3, 4, 3}};
  require(region.contains({2, 3, 3}) && !region.contains({2, 3, 2}),
          "Slice rectangle included another slice");
  unsigned samples = 0;
  const auto hits = sliceRegionMatches(region, 4, [&](glm::ivec3 p) -> std::optional<unsigned> {
    require(region.contains(p), "Slice intersection visited a sample outside selection");
    ++samples;
    return p.x == 2 ? std::nullopt : std::optional<unsigned>(p.x);
  });
  require(samples == 9 && hits == std::vector<uint8_t>({0, 1, 0, 1}),
          "Slice intersection lost multiple owners or included outside samples");
  std::cout << "PASS native slice mapping and multi-owner region intersection\n";
}

void allBranchGeometryTest(unsigned leaves) {
  topology::Renderer renderer;
  topology::Graph graph;
  graph.nodes.resize(leaves + 1);
  graph.nodes[0].position = {0, 0};
  for (unsigned i = 1; i <= leaves; ++i) {
    graph.nodes[i].position = {-1.f + 2.f * i / leaves, 1};
    graph.edges.push_back({0, i, {graph.nodes[0].position, graph.nodes[i].position}});
  }
  const auto render = [&](const topology::Graph &g, bool highlight = false) {
    const std::vector<uint8_t> nodes(highlight ? g.nodes.size() : 0, 1);
    const std::vector<uint8_t> edges(highlight ? g.edges.size() : 0, 1);
    GLuint query = 0, triangles = 0;
    glGenQueries(1, &query);
    glBeginQuery(GL_PRIMITIVES_GENERATED, query);
    renderer.drawGraph({0, 0, 32, 32}, g, 0, 1, .5f, false, -1, false, {}, nodes, edges);
    glEndQuery(GL_PRIMITIVES_GENERATED);
    glGetQueryObjectuiv(query, GL_QUERY_RESULT, &triangles);
    glDeleteQueries(1, &query);
    require(glGetError() == GL_NO_ERROR, "All-branch graph drawing caused an OpenGL error");
    return triangles;
  };
  const auto background = render({});
  const auto triangles = render(graph);
  // Two triangles per edge, one GPU point per node and per sweep intersection.
  require(triangles == background + leaves * 2 + (leaves + 1) + leaves,
          "All-branch drawing silently discarded graph nodes or edges");
  require(render(graph, true) == triangles, "Linked highlighting added or removed graph geometry");
  GLint bytes = 0;
  glGetBufferParameteriv(GL_ARRAY_BUFFER, GL_BUFFER_SIZE, &bytes);
  require(bytes <= 2 * 1024 * 1024, "All-branch drawing allocated an unbounded GPU geometry buffer");
  std::cout << "PASS " << graph.nodes.size() << " graph nodes retained; GPU geometry buffer " << bytes << " bytes\n";

  if (leaves == 20000) {
    const auto render3d = [&](const topology::Graph &g, const std::vector<glm::vec3> &positions) {
      GLuint query = 0, primitives = 0;
      glGenQueries(1, &query);
      glBeginQuery(GL_PRIMITIVES_GENERATED, query);
      renderer.drawGraph3D({0, 0, 32, 32}, g, positions, topology::Camera{}, 0, 1, .5f, -1);
      glEndQuery(GL_PRIMITIVES_GENERATED);
      glGetQueryObjectuiv(query, GL_QUERY_RESULT, &primitives);
      glDeleteQueries(1, &query);
      return primitives;
    };
    std::vector<glm::vec3> positions;
    for (const auto &node : graph.nodes) positions.emplace_back(node.position, 0);
    const auto background3d = render3d({}, {});
    require(render3d(graph, positions) == background3d + leaves * 2 + leaves + 1,
            "Batched 3D graph lost nodes or edges");
    GLint program = 0, screenSpace = -1;
    glGetIntegerv(GL_CURRENT_PROGRAM, &program);
    glGetUniformiv(program, glGetUniformLocation(program, "screenSpace"), &screenSpace);
    require(screenSpace == 0, "3D graph inherited 2D marker sizing");
    require(render(graph) == triangles, "Returning to 2D changed the all-branch graph");
    glGetIntegerv(GL_CURRENT_PROGRAM, &program);
    glGetUniformiv(program, glGetUniformLocation(program, "screenSpace"), &screenSpace);
    require(screenSpace == 1, "2D graph inherited 3D marker sizing");
  }

  topology::Buffer buffer;
  std::vector<topology::RenderVertex> vertices(3);
  buffer.upload(vertices, {0, 1, 2});
  bool rejected = false;
  try { buffer.upload(vertices, {0, 1, 3}); }
  catch (const std::invalid_argument &) { rejected = true; }
  require(rejected, "Out-of-range geometry indices reached the GPU");
  GLuint query = 0, primitives = 1;
  glGenQueries(1, &query);
  glBeginQuery(GL_PRIMITIVES_GENERATED, query);
  buffer.draw(GL_TRIANGLES);
  glEndQuery(GL_PRIMITIVES_GENERATED);
  glGetQueryObjectuiv(query, GL_QUERY_RESULT, &primitives);
  glDeleteQueries(1, &query);
  require(primitives == 0, "Rejected geometry upload retained an unsafe draw count");
  buffer.upload(vertices, {0, 1, 2});
  require(glGetError() == GL_NO_ERROR, "Geometry buffer did not recover after a rejected upload");
}
}

int main(int argc, char **argv) {
  try {
    require(argc == 2 || argc == 3, "Expected a CT fixture directory and optional graph stress size");
    topology::Window window(true);
    topology::Gui gui(window.handle());
    const auto leaves = argc == 3 ? std::stoul(argv[2]) : 20000ul;
    require(leaves > 0 && leaves <= 1000000, "Graph stress size must be 1..1000000");
    allBranchGeometryTest(leaves);
    sliceRegionTests();
    topology::MedicalView view(argv[1], 1, 0, 5, -1, false, 20, true, true);
    const auto frame = [&](bool openDomain = false, bool openGuides = false) {
      glfwPollEvents();
      gui.beginFrame();
      if (openDomain) {
        // Use the trigger's real ID scope, without depending on pixel coordinates.
        ImGui::Begin("CT header");
        ImGui::OpenPopup("Analysis domain");
        ImGui::End();
      }
      if (openGuides) {
        ImGui::Begin("CT controls");
        ImGui::OpenPopup("Dataset guides");
        ImGui::End();
      }
      int width, height;
      glfwGetFramebufferSize(window.handle(), &width, &height);
      glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
      view.frame(width, height);
      gui.render();
      glfwSwapBuffers(window.handle());
    };
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(20);
    while (!view.ready() && std::chrono::steady_clock::now() < deadline) {
      frame();
      require(view.error().empty(), view.error().c_str());
    }
    require(view.ready(), "CT preview did not become ready");
    for (const auto size : {ImVec2(1000, 760), ImVec2(1440, 960)}) {
      glfwSetWindowSize(window.handle(), int(size.x), int(size.y));
      frame();
      frame(true);
      frame(); // Settle popup auto-sizing before checking its final geometry.
      auto &context = *ImGui::GetCurrentContext();
      ImGuiWindow *popup = nullptr;
      for (auto *candidate : context.Windows)
        if (candidate->Active && (candidate->Flags & ImGuiWindowFlags_Popup)) popup = candidate;
      require(popup != nullptr, "ROI popup did not open");
      const auto display = ImGui::GetIO().DisplaySize;
      require(popup->Pos.x >= 0 && popup->Pos.y >= 0 &&
                  popup->Pos.x + popup->Size.x <= display.x &&
                  popup->Pos.y + popup->Size.y <= display.y,
              "ROI popup escaped the viewport");
      require(popup->ScrollMax.x == 0, "ROI popup content overflows horizontally");
      auto *annotations = ImGui::GetBackgroundDrawList();
      require(!annotations->VtxBuffer.empty(), "Scene labels bypass the popup-safe annotation layer");
      auto *draw = ImGui::GetDrawData();
      int annotationIndex = -1, popupIndex = -1;
      for (int i = 0; i < draw->CmdListsCount; ++i) {
        if (draw->CmdLists[i] == annotations) annotationIndex = i;
        if (draw->CmdLists[i] == popup->DrawList) popupIndex = i;
      }
      require(annotationIndex >= 0 && popupIndex > annotationIndex,
              "Scene annotations render on top of the ROI popup");
      require(context.NavWindow == popup && context.NavId != 0,
              "ROI controls did not receive keyboard focus");
      popup->StateStorage.SetInt(popup->GetID("Cache"), 1);
      popup->StateStorage.SetInt(popup->GetID("ROI help"), 1);
      frame();
      frame();
      require(popup->Pos.y + popup->Size.y <= ImGui::GetIO().DisplaySize.y && popup->ScrollMax.x == 0,
              "Expanded help made the ROI popup overflow");
      ImGui::GetIO().AddKeyEvent(ImGuiKey_Escape, true);
      frame();
      ImGui::GetIO().AddKeyEvent(ImGuiKey_Escape, false);
      frame();
      require(!ImGui::IsPopupOpen(nullptr, ImGuiPopupFlags_AnyPopupId | ImGuiPopupFlags_AnyPopupLevel),
              "Escape did not close the ROI popup");
      require(glGetError() == GL_NO_ERROR, "Medical popup rendering caused an OpenGL error");
      frame(false, true); frame(); frame();
      ImGuiWindow *guides = nullptr;
      for (auto *candidate : context.Windows)
        if (candidate->Active && (candidate->Flags & ImGuiWindowFlags_Popup)) guides = candidate;
      require(guides && guides->Pos.x >= 0 && guides->Pos.y >= 0 &&
                  guides->Pos.x + guides->Size.x <= display.x &&
                  guides->Pos.y + guides->Size.y <= display.y && guides->ScrollMax.x == 0,
              "Dataset guides popup escaped viewport or overflowed");
      ImGui::GetIO().AddKeyEvent(ImGuiKey_Escape, true); frame();
      require(view.capturesEscape(), "Guide popup dismissal also requested application exit");
      ImGui::GetIO().AddKeyEvent(ImGuiKey_Escape, false); frame();
    }
    std::cout << "PASS ROI popup bounds, scene layering, keyboard focus and dismissal\n";
    const auto display = ImGui::GetIO().DisplaySize;
    // Keep the floating editor from intercepting the slice gesture.
    ImGui::SetWindowPos("Trilinear branches / analysis box", {display.x - 540, 174});
    frame();
    const float left = (display.x - 36) * .52f;
    const float content = std::max(120.f, display.y - 405);
    const ImVec2 center(12 + left * .5f, 174 + content * .59f + 8 + (content * .41f - 8) * .5f);
    auto &io = ImGui::GetIO();
    io.AddMousePosEvent(center.x, center.y);
    frame(); frame();
    io.AddKeyEvent(ImGuiMod_Shift, true);
    io.AddMouseButtonEvent(0, true);
    frame();
    io.AddMousePosEvent(center.x + 10, center.y + 5);
    frame();
    io.AddMouseButtonEvent(0, false);
    frame();
    io.AddKeyEvent(ImGuiMod_Shift, false);
    frame();
    require(view.linkedSliceMatches() > 0, "Shift-drag on CT slice did not mark tree branches");
    require(view.error().empty(), view.error().c_str());
    require(glGetError() == GL_NO_ERROR, "Linked region drawing caused an OpenGL error");
    std::cout << "PASS CT Shift-drag linked " << view.linkedSliceMatches() << " visible branches\n";
    for (int mode = 0; mode < 5; ++mode) {
      topology::MedicalView other(argv[1], 1, 0, mode, -1);
      const auto otherFrame = [&] {
        glfwPollEvents(); gui.beginFrame();
        int width, height;
        glfwGetFramebufferSize(window.handle(), &width, &height);
        glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
        other.frame(width, height); gui.render(); glfwSwapBuffers(window.handle());
      };
      const auto until = std::chrono::steady_clock::now() + std::chrono::seconds(20);
      while (!other.ready() && std::chrono::steady_clock::now() < until) {
        otherFrame(); require(other.error().empty(), other.error().c_str());
      }
      require(other.ready(), "Discrete/PL viewer did not become ready");
      io.AddMousePosEvent(center.x, center.y); otherFrame(); otherFrame();
      io.AddKeyEvent(ImGuiMod_Shift, true); io.AddMouseButtonEvent(0, true); otherFrame();
      io.AddMousePosEvent(center.x + 10, center.y + 5); otherFrame();
      io.AddMouseButtonEvent(0, false); otherFrame();
      io.AddKeyEvent(ImGuiMod_Shift, false); otherFrame();
      require(other.linkedSliceMatches() > 0, "CT rectangle did not link discrete/PL node membership");
      require(glGetError() == GL_NO_ERROR, "Discrete/PL linked rendering caused an OpenGL error");
    }
    std::cout << "PASS CT rectangle linking across Mapper, merge, split, Reeb preview and PL\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
