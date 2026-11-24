#include "topology/app/Gui.hpp"
#include "topology/app/MedicalView.hpp"
#include "topology/graphics/Window.hpp"
#include <imgui.h>
#include <imgui_internal.h>
#include <imgui_impl_glfw.h>
#include <glm/gtc/type_precision.hpp>
#include <chrono>
#include <algorithm>
#include <iostream>
#include <string>
#include <stdexcept>

namespace topology {
struct MedicalExplorationChecks {
  static glm::vec2 nodePixel(const MedicalView &view, glm::ivec3 sample) {
    const auto region = view.trilinear_->vertexRegions.at(view.organ_.index(sample));
    if (region.kind != ContourRegion::Kind::Node)
      throw std::runtime_error("Expected an extremum in the CT fixture");
    const auto it = std::find(view.visibleNodes_.begin(), view.visibleNodes_.end(), region.index);
    if (it == view.visibleNodes_.end()) throw std::runtime_error("Tree hid a CT extremum");
    const auto size = ImGui::GetIO().DisplaySize;
    const auto left = (size.x - 36) * .52f;
    const auto extent = glm::vec2(size.x - left - 112, std::max(120.f, size.y - 332) - 38);
    const auto bounds = view.graphView_.bounds(view.organ_.minimum, view.organ_.maximum);
    const auto position = view.visible_.nodes[it - view.visibleNodes_.begin()].position;
    return {left + 100 + (position.x - bounds.x) / (bounds.y - bounds.x) * extent.x,
            212 + (1.f - (position.y - bounds.z) / (bounds.w - bounds.z)) * extent.y};
  }

  static void checkSelection(const MedicalView &view, glm::ivec3 sample) {
    const auto expected = view.trilinear_->vertexRegions.at(view.organ_.index(sample));
    if (view.exploration_->constructionCriterion != TrilinearBranchCriterion::SampleSupportHypervolume)
      throw std::runtime_error("Native trilinear hierarchy did not default to sample-support hypervolume");
    if (view.selectedElement() != int(expected.index) || view.currentSlice() != sample.z) {
      const auto &io = ImGui::GetIO();
      throw std::runtime_error("Clicked node and selected axial slice are not synchronized: node " +
          std::to_string(view.selectedElement()) + " / " + std::to_string(expected.index) +
          ", slice " + std::to_string(view.currentSlice()) + " / " + std::to_string(sample.z) +
          ", cursor " + std::to_string(io.MousePos.x) + ", " + std::to_string(io.MousePos.y) +
          ", captured " + std::to_string(io.WantCaptureMouse));
    }
  }

  static void customize(MedicalView &view, glm::vec4 material) {
    auto &transfer = view.nodeTransfers_.at(view.selectedElement());
    transfer.points.fill(material);
    view.updateNodeAppearance();
  }
};
}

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

void materialTreeTest() {
  topology::Renderer renderer;
  topology::Graph graph;
  graph.nodes.resize(3);
  graph.nodes[0].position = {-.65f, 1};
  graph.nodes[1].position = {.65f, 1};
  graph.nodes[2].position = {0, 0};
  graph.edges = {{2, 0, {graph.nodes[2].position, graph.nodes[0].position}},
                 {2, 1, {graph.nodes[2].position, graph.nodes[1].position}}};
  const auto count = [&](bool transparent, bool highlight) {
    renderer.drawGraph({0, 0, 320, 240}, graph, 0, 1, -1, false, -1, false,
        {}, {}, highlight ? std::vector<uint8_t>{2, 0} : std::vector<uint8_t>{},
        [&](unsigned edge, float hu) {
          require(hu >= 0 && hu <= 1, "TF tree used ranks or out-of-range HU");
          return edge ? glm::vec4(0, 0, 1, transparent ? 0 : .5f) : glm::vec4(1, 0, 0, .5f);
        });
    std::vector<unsigned char> pixels(320*240*3);
    glReadPixels(0, 0, 320, 240, GL_RGB, GL_UNSIGNED_BYTE, pixels.data());
    glm::ivec2 colors{};
    for (unsigned i = 0; i < pixels.size(); i += 3) {
      colors.x += pixels[i] > 150 && pixels[i+1] < 40 && pixels[i+2] < 40;
      colors.y += pixels[i+2] > 150 && pixels[i+1] < 40 && pixels[i] < 40;
    }
    return colors;
  };
  const auto opaque = count(false, false), dashed = count(true, false), selected = count(true, true);
  require(opaque.x > 200 && opaque.y > 200 &&
              dashed.y > opaque.y*.3 && dashed.y < opaque.y*.75,
          "TF colors/transparent dashes are not visible in the actual 2D renderer");
  require(selected.x == dashed.x && selected.y == dashed.y,
          "Selection outlines replaced material colors in the tree");
  require(glGetError() == GL_NO_ERROR, "Material tree caused an OpenGL error");
  std::cout << "PASS actual tree TF colors, transparent dashes and independent selection outlines\n";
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
    materialTreeTest();
    sliceRegionTests();

    glfwSetWindowSize(window.handle(), 1200, 820);
    topology::MedicalView view(argv[1], 1, 0, 5, -1, true, 20, true, true);
    const auto frame = [&](auto inspect) {
      glfwPollEvents();
      gui.beginFrame();
      int width, height;
      glfwGetFramebufferSize(window.handle(), &width, &height);
      glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
      view.frame(width, height);
      gui.render();
      inspect(width, height);
      glfwSwapBuffers(window.handle());
    };
    const auto draw = [&] { frame([](int, int) {}); };
    // The first frame can compile a shader before the next call can consume
    // the worker result, especially on software GL.
    draw();
    draw();
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(20);
    while (!view.ready() && std::chrono::steady_clock::now() < deadline) {
      draw();
      require(view.error().empty(), view.error().c_str());
    }
    require(view.ready(), "CT graph did not become ready");
    const auto click = [&](glm::ivec3 sample) {
      const auto pixel = topology::MedicalExplorationChecks::nodePixel(view, sample);
      ImGui_ImplGlfw_CursorEnterCallback(window.handle(), GLFW_TRUE);
      ImGui_ImplGlfw_CursorPosCallback(window.handle(), pixel.x, pixel.y);
      draw();
      ImGui_ImplGlfw_MouseButtonCallback(window.handle(), GLFW_MOUSE_BUTTON_LEFT, GLFW_PRESS, 0);
      draw();
      ImGui_ImplGlfw_MouseButtonCallback(window.handle(), GLFW_MOUSE_BUTTON_LEFT, GLFW_RELEASE, 0);
      draw();
      topology::MedicalExplorationChecks::checkSelection(view, sample);
    };

    const auto checkPixels = [&](glm::ivec3 selected, glm::ivec3 other, bool blue) {
      frame([&](int width, int height) {
        const auto size = ImGui::GetIO().DisplaySize;
        const auto left = (size.x - 36) * .52f;
        const auto content = std::max(120.f, size.y - 332);
        const auto sliceHeight = content * .41f - 8;
        const auto sliceTop = 174 + content * .59f + 8;
        const auto samplePixel = [&](glm::ivec3 sample) {
          const auto uv = topology::sliceScreenUv((glm::vec2(sample) + .5f) / glm::vec2(5, 3),
                                                   (left / sliceHeight) / (5.f / 3.f));
          glm::u8vec4 color(0);
          glReadPixels(int((12 + uv.x * left) * width / size.x),
                       int((size.y - sliceTop - (1 - uv.y) * sliceHeight) * height / size.y),
                       1, 1, GL_RGBA, GL_UNSIGNED_BYTE, &color.x);
          return color;
        };
        const auto focus = samplePixel(selected);
        const auto context = samplePixel(other);
        const auto isFocus = [blue](glm::u8vec4 color) {
          return blue ? color.b > color.r + 55 && color.b > color.g + 55
                      : color.r > color.b + 55 && color.g > color.b + 55;
        };
        require(isFocus(focus), "Selected slice sample did not show its applied material");
        require(std::abs(int(context.r) - context.g) < 4 && std::abs(int(context.g) - context.b) < 4,
                "Another peak at the same HU changed when applying the node-local transfer");

        const int volumeWidth = int(left * width / size.x);
        const int volumeHeight = int(content * .59f * height / size.y);
        std::vector<glm::u8vec4> pixels(std::size_t(volumeWidth) * volumeHeight);
        glReadPixels(int(12 * width / size.x), int((size.y - 174) * height / size.y) - volumeHeight,
                     volumeWidth, volumeHeight, GL_RGBA, GL_UNSIGNED_BYTE, pixels.data());
        require(std::count_if(pixels.begin(), pixels.end(), isFocus) > 4,
                "DVR did not show the selected material");
        require(glGetError() == GL_NO_ERROR, "Node-linked CT rendering caused an OpenGL error");
      });
    };

    const glm::ivec3 leftPeak{1, 1, 1}, rightPeak{3, 1, 1};
    click(leftPeak);
    checkPixels(leftPeak, rightPeak, false);
    auto *controls = ImGui::FindWindowByName("CT controls");
    require(controls, "CT controls were not drawn");
    ImGui::ActivateItemByID(controls->GetID("Local transfer function..."));
    draw();
    require(!ImGui::GetCurrentContext()->OpenPopupStack.empty(),
            "Node-local transfer popup did not open");
    auto *popup = ImGui::GetCurrentContext()->OpenPopupStack.back().Window;
    require(popup, "Node-local transfer popup has no active window");
    ImGui::ActivateItemByID(popup->GetID("Customize"));
    draw();
    topology::MedicalExplorationChecks::customize(view, {.04f, .08f, 1.f, .35f});
    ImGui::ClosePopupToLevel(0, true);
    checkPixels(leftPeak, rightPeak, true);
    click(rightPeak);
    checkPixels(rightPeak, leftPeak, false);
    click(leftPeak);
    checkPixels(leftPeak, rightPeak, true);
    require(!ImGui::FindWindowByName("Trilinear branches / analysis box"),
            "Selecting a node opened the retired branch editor");
    std::cout << "PASS exact graph node selection, DVR and CT slice highlighting, and node-local transfer persistence\n";
  } catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
