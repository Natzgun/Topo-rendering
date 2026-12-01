#include "topology/app/Gui.hpp"
#include "topology/app/MedicalView.hpp"
#include "topology/app/BasinView.hpp"
#include <thread>
#include <cstring>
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
struct BasinViewChecks {
  static void run(const char *image, const char *dest, ResearchSequence sequence, Gui &gui) {
    const auto check = [](bool ok, const char *message) { if (!ok) throw std::runtime_error(message); };
    BasinViewOptions options;
    options.image = image;
    options.sequence = sequence;
    const bool flair = sequence == ResearchSequence::Flair;
    if (flair) {
      // BraTS 2021 case 00495; selected from the original FLAIR alone.
      options.roi = VolumeBox{{64,124,72},{124,202,116}};
      options.zeroBackground = true;
    } else if (sequence == ResearchSequence::Mra) {
      options.roi = VolumeBox{{100,150,14},{132,182,24}};
      options.calibration = VolumeBox{{100,100,0},{215,285,100}};
    } else options.roi = VolumeBox{{230,200,30},{254,224,42}};
    BasinView view(options, true);
    view.pending_.wait();
    const auto frame = [&](bool dvr, bool seedPanel = false) {
      glfwPollEvents();
      gui.beginFrame();
      if (dvr) { ImGui::SetNextWindowSize({570,420}); ImGui::Begin("DVR QA"); view.drawDvr(); ImGui::End(); }
      else if (seedPanel) { ImGui::SetNextWindowSize({570,420}); ImGui::Begin("Seed QA"); view.drawSlice(); ImGui::End(); }
      else view.frame();
      gui.render();
      check(glGetError() == GL_NO_ERROR, "Basin viewer produced an OpenGL error");
    };
    frame(false);
    check(view.ready() && view.error().empty() && view.partition_ && !view.partition_->contacts.empty(), "Could not build basin viewer fixture");
    unsigned focus = view.partition_->contacts.front().a;
    if (flair) {
      view.seedInput_ = {94, 178};
      view.goTo(85);
      const auto expected = view.navigation_->ownerAt({94,178,85});
      check(expected.has_value(), "FLAIR seed is outside the analysis box");
      frame(false, true);
      auto *panel = ImGui::FindWindowByName("Seed QA");
      check(panel, "Original slice panel was not rendered");
      ImGui::ActivateItemByID(panel->GetID("Select from coordinates"));
      frame(false, true);
      check(view.navigation_->selection() == std::vector<unsigned>{*expected}, "FLAIR seed did not select its native owner");
      focus = *expected;
    }
    const auto contact = view.navigation_->contacts(focus).at(0);
    const auto &edge = view.partition_->contacts[contact];
    const auto neighbor = edge.a == focus ? edge.b : edge.a;
    if (flair) {
      const auto mark = [&](BasinView::Mark mode, glm::ivec3 p) {
        view.markMode_ = mode;
        view.seedInput_ = glm::ivec2(p);
        view.goTo(p.z);
        frame(false, true);
        auto *panel = ImGui::FindWindowByName("Seed QA");
        ImGui::ActivateItemByID(panel->GetID("Mark from coordinates"));
        frame(false, true);
        check(view.markMode_ == BasinView::Mark::None, "Mark was not committed by the slice button");
      };
      const glm::ivec3 seed{94,178,85};
      const auto pointIn = [&](unsigned basin, bool notSeed = false) {
        const auto &region = view.partition_->regions.at(basin);
        for (auto i = region.begin; i < region.end; ++i) {
          const auto p = view.renderVolume_.coordinates(view.partition_->members.at(i)) + view.roi_.low;
          if (!notSeed || p != seed) return p;
        }
        throw std::runtime_error("Expected another point in the BraTS region");
      };
      mark(BasinView::Mark::Target, seed);
      mark(BasinView::Mark::Neighbor, pointIn(neighbor));
      check(!view.vetoed() && view.vetoed(neighbor), "Negative mark did not veto the proposed neighbor");
      mark(BasinView::Mark::Neighbor, pointIn(focus, true));
      check(view.vetoed(), "Shared mark did not veto the current basin");
      const auto q = view.partition_->q;
      view.reviewed_ = view.navigation_->selection();
      check(std::strlen(dest) < view.exportParent_.size(), "Export path is too long for fixture");
      std::strcpy(view.exportParent_.data(), dest);
      view.exportReview();
      check(std::filesystem::is_empty(dest), "Vetoed selection was exported");
      view.goTo(85);
      view.startLeakSweep();
      check(view.pendingSweep_.valid(), "FLAIR sweep did not start");
      view.pendingSweep_.wait();
      frame(false);
      check(view.leakSweep_ && view.leakSweep_->first && view.leakSweep_->first->step == 0 &&
            view.slice_ == view.negative_->z && view.partition_->q == q &&
            view.navigation_->selection() == std::vector<unsigned>{focus},
            "Sweep did not detect the initial FLAIR mixture without changing the active partition");
      view.positive_.reset(); view.negative_.reset(); view.leakSweep_.reset(); view.reviewed_.clear();
    }
    view.selectRegion(focus);
    view.confirmMaterial(false);
    view.selectRegion(neighbor);
    view.confirmMaterial(false);
    check(view.materials_.basinGroups[focus] == 1 && view.materials_.basinGroups[neighbor] == 2, "Confirmed groups did not stay independent");
    view.selectRegion(focus);
    view.navigation_->previewContact(contact);
    view.goTo(edge.bestSourceSlice);
    frame(false);
    check(view.navigation_->neighbor() == neighbor && view.slice_ == edge.bestSourceSlice &&
          view.navigation_->selection() == std::vector<unsigned>{focus}, "Contact preview changed support or lost the contact slice");
    view.navigation_->accept();
    view.confirmMaterial(false);
    check(view.conflict_.size() == 2 && view.materials_.rows.size() == 2, "Overlapping assignments were not blocked");
    view.confirmMaterial(true);
    check(view.materials_.basinGroups[edge.a] == 3 && view.materials_.basinGroups[edge.b] == 3, "Explicit reassignment did not take effect");
    view.contextMode_ = 2;
    frame(true);
    check(view.renderSize_.x > 0 && view.renderSize_.y > 0, "DVR did not render to its framebuffer");
    check(std::strlen(dest) < view.exportParent_.size(), "Export path is too long for fixture");
    std::strcpy(view.exportParent_.data(), dest);
    view.exportReview();
    check(std::filesystem::is_empty(dest), "Unreviewed selection was exported");
    view.reviewed_ = view.navigation_->selection();
    view.contextMode_ = 3;
    frame(true);
    view.contextMode_ = 0;
    frame(true);
    view.exportReview();
    const auto it = std::filesystem::directory_iterator(dest);
    check(it != std::filesystem::directory_iterator{}, "Reviewed selection did not export");
    const auto folder = it->path();
    const auto mask = loadResearchLabels(*view.series_, folder / "reviewed.nii.gz");
    const auto proposal = loadResearchLabels(*view.series_, folder / "proposal.nii.gz");
    std::vector<uint8_t> expected(mask.size(), 0), first(mask.size(), 0);
    for (auto member : view.selectedMembers()) expected.at(view.renderVolume_.sourceIds.at(member)) = 1;
    const auto &initial = view.partition_->regions.at(focus);
    for (auto j = initial.begin; j < initial.end; ++j)
      first.at(view.renderVolume_.sourceIds.at(view.partition_->members.at(j))) = 1;
    check(mask == expected && proposal == first && first != expected, "Export lost native IDs or confused proposal with review");
    const auto reloaded = loadResearchSeries(folder / "reviewed.nii.gz", ResearchSequence::Ct);
    check(reloaded.dimensions == view.series_->dimensions && reloaded.voxelToPatient == view.series_->voxelToPatient,
          "Reviewed export changed the native dimensions or affine");
    std::cout << "Basin material, DVR and reviewed export passed; contact k=" << edge.bestSourceSlice
              << ", initial voxels=" << initial.end - initial.begin
              << ", union voxels=" << view.selectedMembers().size() << '\n';
  }
};
struct MedicalExplorationChecks {
  template <typename Draw>
  static void visitBasins(MedicalView &view, const Draw &draw, bool compute = false) {
    const auto expect = [](bool ok, const char *message) { if (!ok) throw std::runtime_error(message); };
    const auto tree = view.trilinear_.get();
    const auto selected = view.selectedElement();
    const auto slice = view.currentSlice();
    auto *header = ImGui::FindWindowByName("CT header");
    expect(header, "CT header was not drawn");
    const auto open = [&] {
      ImGui::ActivateItemByID(header->GetID("Basin review..."));
      draw();
      const auto &stack = ImGui::GetCurrentContext()->OpenPopupStack;
      expect(!stack.empty() && stack.back().Window, "Could not open the basin box editor from CT");
      return stack.back().Window;
    };
    auto *popup = open();
    ImGui::ActivateItemByID(popup->GetID("Open basin box"));
    draw();
    expect(view.basinPending_.valid() || view.basinActive_, "Did not start opening the basin box");
    if (view.basinPending_.valid()) view.basinPending_.wait();
    draw();
    expect(view.basinActive_ && view.basinReview_ && view.basinReview_->ready() && view.basinSource_ == view.source_->ctFile,
           "CT did not open the on-demand review for the active native image");
    auto *basinWindow = ImGui::FindWindowByName("Basin research viewer");
    expect(basinWindow, "Basin viewer was not drawn");
    const auto back = [&] {
      ImGui::ActivateItemByID(basinWindow->GetID("Back to CT viewer"));
      draw();
      expect(!view.basinActive_ && view.trilinear_.get() == tree && view.selectedElement() == selected && view.currentSlice() == slice,
             "Returning from basin review changed the trilinear state");
      draw();
    };
    const auto *review = view.basinReview_.get();
    if (compute) {
      ImGui::ActivateItemByID(basinWindow->GetID("Compute basins"));
      draw();
      expect(!review->ready(), "The CT bridge did not start basin computation on demand");
      const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(20);
      while (!review->ready() && std::chrono::steady_clock::now() < deadline) draw();
      expect(review->ready() && review->error().empty(), "Could not compute basins in the CT case");
    }
    back();
    popup = open();
    ImGui::ActivateItemByID(popup->GetID("Resume basin review"));
    draw();
    draw();
    expect(view.basinActive_ && view.basinReview_.get() == review && !view.basinPending_.valid(), "Basin review was not retained");
    back();
    if (!tree || !basinBackendAvailable()) return;
    const glm::ivec3 local{1, 1, 1};
    view.setStudySeed(local);
    popup = open();
    ImGui::ActivateItemByID(popup->GetID("Compare graph with basins"));
    draw();
    if (view.basinPending_.valid()) view.basinPending_.wait();
    draw();
    auto *comparison = view.basinReview_.get();
    expect(view.basinActive_ && comparison && comparison->graphSupport_ &&
           comparison->graphSupport_->seed == local + view.organ_.offset &&
           comparison->roi_.low == view.organ_.offset && comparison->roi_.high == view.organ_.offset + view.organ_.dimensions,
           "Graph comparison did not share the exact native seed and box");
    ImGui::ActivateItemByID(basinWindow->GetID("Compute basins"));
    draw();
    expect(comparison->pending_.valid(), "Comparison did not start basin computation");
    comparison->pending_.wait();
    draw();
    const auto owner = comparison->navigation_->ownerAt(comparison->graphSupport_->seed).value();
    const auto branch = view.exploration_->nativeBranch.at(view.organ_.index(local));
    std::vector<unsigned> different(view.organ_.dimensions.z);
    for (unsigned i = 0; i < view.organ_.mask.size(); ++i) {
      const bool graph = view.exploration_->nativeBranch.at(i) == branch;
      const bool basin = comparison->partition_->owner.at(i) == owner;
      expect(comparison->comparison_.at(i) == unsigned(graph) + 2 * unsigned(basin), "Comparison mislabeled a native voxel");
      if (graph != basin) ++different[view.organ_.coordinates(i).z];
    }
    const auto best = std::max_element(different.begin(), different.end());
    expect(*best && comparison->disagreementSlice_ == view.organ_.offset.z + int(best - different.begin()) &&
           comparison->slice_ == *comparison->disagreementSlice_, "Comparison did not navigate to the first maximum disagreement cut");
    back();
    expect(view.comparisonAvailable(), "The main DVR could not access the computed comparison");
    const auto camera = view.camera_;
    const auto snapshot = comparison->comparison_;
    const auto originalSettings = view.renderSettings_;
    view.renderSettings_.contextOpacity = 0;
    view.previewComparison(1); draw();
    expect(comparison->comparisonFocus_ == 1, "Main DVR did not render the graph proposal");
    view.previewComparison(2); draw();
    expect(comparison->comparisonFocus_ == 2 && comparison->comparison_ == snapshot &&
           view.camera_.yaw == camera.yaw && view.camera_.pitch == camera.pitch && view.camera_.distance == camera.distance,
           "DVR proposal switching changed the camera or native comparison");
    view.previewComparison(0); view.renderSettings_ = originalSettings; draw();
    expect(view.selectedElement() == selected && view.currentSlice() == slice,
           "DVR preview overwrote the original graph selection or slice");

    const auto n = view.graph_.nodes.size();
    const auto saved = view.branchTransfer_->representative;
    const auto localTransfers = view.nodeTransfers_.size();
    view.branchTransfer_->representative = view.branches_->representatives(1e9f);
    view.groupedGraph_ = true; view.filterGraph();
    expect(view.visible_.nodes.size() < n && view.trilinear_.get() == tree &&
           view.nodeTransfers_.size() == localTransfers, "Grouped drawing did not reduce points without replacing the tree or materials");
    view.branchTransfer_->representative = saved;
    view.groupedGraph_ = false; view.filterGraph();
    expect(view.visible_.nodes.size() == n && view.selectedElement() == selected && view.currentSlice() == slice,
           "Original graph detail, selected node or slice was not restored");
    draw();
  }
  static glm::vec2 nodePixel(const MedicalView &view, glm::ivec3 sample) {
    const auto region = view.trilinear_->vertexRegions.at(view.organ_.index(sample));
    if (region.kind != ContourRegion::Kind::Node)
      throw std::runtime_error("Expected an extremum in the CT fixture");
    const auto it = std::find(view.visibleNodes_.begin(), view.visibleNodes_.end(), region.index);
    if (it == view.visibleNodes_.end()) throw std::runtime_error("Tree hid a CT extremum");
    const auto size = ImGui::GetIO().DisplaySize;
    const auto layout = view.layout({size.x, size.y});
    const auto bounds = view.graphView_.bounds(view.organ_.minimum, view.organ_.maximum);
    const auto position = view.visible_.nodes[it - view.visibleNodes_.begin()].position;
    return {layout.graphPos.x + (position.x - bounds.x) / (bounds.y - bounds.x) * layout.graphSize.x,
            layout.graphPos.y + (1.f - (position.y - bounds.z) / (bounds.w - bounds.z)) * layout.graphSize.y};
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

  // WP5: a node of the trunk (root branch) reports its range and selects nothing;
  // the explicit trunk action still works.
  static bool isTrunk(const MedicalView &view, glm::ivec3 sample) {
    const auto region = view.trilinear_->vertexRegions.at(view.organ_.index(sample));
    return view.branches_->branches.at(view.branches_->nodeBranch.at(region.index)).parent < 0;
  }
  static void allowTrunk(MedicalView &view, bool allowed) { view.trunkSelectable_ = allowed; }
  static void checkTrunkIsContext(MedicalView &view) {
    for (unsigned i = 0; i < view.visibleNodes_.size(); ++i) {
      const auto branch = view.branches_->nodeBranch.at(view.visibleNodes_[i]);
      if (view.branches_->branches.at(branch).parent >= 0) continue;
      view.select(int(i));
      if (view.selectedBranch_ != -1 || view.navigationMessage_.find("Trunk (context)") == std::string::npos)
        throw std::runtime_error("A trunk click selected the whole volume instead of reporting context");
      view.trunkSelectable_ = true;
      view.selectBranch(int(branch));
      view.trunkSelectable_ = false;
      if (view.selectedBranch_ != int(branch)) throw std::runtime_error("Explicit trunk selection failed");
      view.selectBranch(-1);
      // "Select trunk on click": a plain click selects and shows the trunk.
      view.trunkOnClick_ = true;
      view.select(int(i));
      view.trunkOnClick_ = false;
      if (view.selectedBranch_ != int(branch) || !view.navigationMessage_.empty())
        throw std::runtime_error("With 'Select trunk on click' a trunk click must select the trunk");
      view.selectBranch(-1);
      return;
    }
    throw std::runtime_error("No trunk node is visible");
  }

  static MedicalView::Layout layout(const MedicalView &view) {
    const auto size = ImGui::GetIO().DisplaySize;
    return view.layout({size.x, size.y});
  }
  // The assigned colour must be drawn on the coloured branch in the graph.
  static void checkGraphColor(const MedicalView &view, glm::vec3 colour) {
    const auto [edges, nodes] = view.graphColors();
    const auto match = [&](const glm::vec4 &c) { return c.a > 0 && glm::length(glm::vec3(c) - colour) < .01f; };
    if (std::none_of(edges.begin(), edges.end(), match) && std::none_of(nodes.begin(), nodes.end(), match))
      throw std::runtime_error("The assigned branch colour is not shown in the graph");
  }
  static bool coloredOnly(const MedicalView &view) { return view.renderSettings_.coloredOnly; }
  // Slice view toggle (original CT / denoised analysis field).
  static bool hasAnalysisField(const MedicalView &view) { return view.hasAnalysisField(); }
  static bool sliceDenoised(const MedicalView &view) { return view.sliceShowsAnalysisField(); }
  static void forceSliceDenoised(MedicalView &view, bool value) { view.sliceDenoised_ = value; }
  // The fixture has no analysis field; pretend one exists (CPU side only) to exercise the control.
  static void pretendAnalysisField(MedicalView &view, bool present) {
    if (present) view.organ_.renderDensity = view.organ_.density;
    else view.organ_.renderDensity.clear();
  }
  static void customize(MedicalView &view, glm::vec4 material) {
    auto &transfer = view.nodeTransfers_.at(view.selectedElement());
    transfer.points.fill(material);
    view.applyNodeColors();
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

void coloredBranchGraphTest() {
  topology::Renderer renderer;
  topology::Graph graph;
  graph.nodes.resize(3);
  graph.nodes[0].position = {-.65f, 1};
  graph.nodes[1].position = {.65f, 1};
  graph.nodes[2].position = {0, 0};
  graph.edges = {{2, 0, {graph.nodes[2].position, graph.nodes[0].position}},
                 {2, 1, {graph.nodes[2].position, graph.nodes[1].position}}};
  const auto blues = [&](const std::vector<glm::vec4> &edges, const std::vector<glm::vec4> &nodes) {
    renderer.drawGraph({0, 0, 320, 240}, graph, 0, 1, -1, false, -1, false, {}, {}, {}, {}, false, {}, {},
                       edges, nodes);
    std::vector<unsigned char> pixels(320 * 240 * 3);
    glReadPixels(0, 0, 320, 240, GL_RGB, GL_UNSIGNED_BYTE, pixels.data());
    unsigned n = 0;
    for (unsigned i = 0; i < pixels.size(); i += 3)
      n += pixels[i + 2] > 150 && pixels[i] < 60 && pixels[i + 1] < 60;
    return n;
  };
  const glm::vec4 blue(.05f, .1f, 1, 1), none(0);
  require(blues({}, {}) < 5, "Graph without assigned colours drew blue");
  const auto edge = blues({blue, none}, {});
  require(edge > 150, "An assigned branch colour was not drawn on its graph edge");
  require(blues({blue, none}, {blue, none, none}) > edge, "An assigned node colour was not drawn");
  require(glGetError() == GL_NO_ERROR, "Coloured graph caused an OpenGL error");
  std::cout << "PASS assigned branch colours are drawn in the graph\n";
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
    if (argc == 5 && std::string(argv[1]) == "--basin-workflow") {
      const std::string sequence = argv[2];
      require(sequence == "ct" || sequence == "mra" || sequence == "flair", "Basin fixture sequence must be ct, mra or flair");
      using topology::ResearchSequence;
      topology::Window window(true);
      topology::Gui gui(window.handle());
      topology::BasinViewChecks::run(argv[3], argv[4], sequence == "flair" ? ResearchSequence::Flair :
                                                       sequence == "mra" ? ResearchSequence::Mra : ResearchSequence::Ct, gui);
      return 0;
    }
    if (argc == 3 && std::string(argv[1]) == "--basin-from-ct") {
      topology::Window window(true);
      topology::Gui gui(window.handle());
      topology::MedicalView view(argv[2], 2, 0, 5, -1, false, 20, true, false, false, 1);
      const auto draw = [&] {
        glfwPollEvents();
        gui.beginFrame();
        int width, height;
        glfwGetFramebufferSize(window.handle(), &width, &height);
        view.frame(width, height);
        gui.render();
        require(glGetError() == GL_NO_ERROR, "CT/basin transition caused an OpenGL error");
      };
      const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(30);
      while (!view.ready() && std::chrono::steady_clock::now() < deadline) {
        draw();
        require(view.error().empty(), view.error().c_str());
      }
      require(view.ready(), "CT preview was not ready");
      topology::MedicalExplorationChecks::visitBasins(view, draw, true);
      std::cout << "CT/basin transition and computation passed\n";
      return 0;
    }
    require(argc == 2 || argc == 3, "Expected a CT fixture directory and optional graph stress size");
    topology::Window window(true);
    topology::Gui gui(window.handle());
    const auto leaves = argc == 3 ? std::stoul(argv[2]) : 20000ul;
    require(leaves > 0 && leaves <= 1000000, "Graph stress size must be 1..1000000");
    allBranchGeometryTest(leaves);
    materialTreeTest();
    coloredBranchGraphTest();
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

    // otherBlue: the other peak keeps a colour assigned earlier (persistent branch colours).
    const auto checkPixels = [&](glm::ivec3 selected, glm::ivec3 other, bool blue, bool otherBlue = false) {
      frame([&](int width, int height) {
        const auto size = ImGui::GetIO().DisplaySize;
        const auto layout = topology::MedicalExplorationChecks::layout(view);
        const auto left = layout.sliceSize.x;
        const auto sliceHeight = layout.sliceSize.y;
        const auto sliceTop = layout.slicePos.y;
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
        if (otherBlue)
          require(context.b > context.r + 55 && context.b > context.g + 55,
                  "A branch colour disappeared when another branch was selected");
        else
          require(std::abs(int(context.r) - context.g) < 4 && std::abs(int(context.g) - context.b) < 4,
                  "Another peak at the same HU changed when applying the node-local transfer");

        const int volumeWidth = int(left * width / size.x);
        const int volumeHeight = int(layout.volumeSize.y * height / size.y);
        std::vector<glm::u8vec4> pixels(std::size_t(volumeWidth) * volumeHeight);
        glReadPixels(int(layout.volumePos.x * width / size.x), int((size.y - layout.volumePos.y) * height / size.y) - volumeHeight,
                     volumeWidth, volumeHeight, GL_RGBA, GL_UNSIGNED_BYTE, pixels.data());
        require(std::count_if(pixels.begin(), pixels.end(), isFocus) > 4,
                "DVR did not show the selected material");
        require(glGetError() == GL_NO_ERROR, "Node-linked CT rendering caused an OpenGL error");
      });
    };

    // One of the two equal peaks carries the trunk (root branch). A plain click on
    // it reports context; the explicit trunk action is used to select it below.
    topology::MedicalExplorationChecks::checkTrunkIsContext(view);
    const bool firstIsTrunk = topology::MedicalExplorationChecks::isTrunk(view, {1, 1, 1});
    const glm::ivec3 leftPeak = firstIsTrunk ? glm::ivec3{3, 1, 1} : glm::ivec3{1, 1, 1};
    const glm::ivec3 rightPeak = firstIsTrunk ? glm::ivec3{1, 1, 1} : glm::ivec3{3, 1, 1};
    click(leftPeak);
    checkPixels(leftPeak, rightPeak, false);
    auto *controls = ImGui::FindWindowByName("CT controls");
    require(controls, "CT controls were not drawn");
    ImGui::ActivateItemByID(controls->GetID("Branch color..."));
    draw();
    require(!ImGui::GetCurrentContext()->OpenPopupStack.empty(),
            "Node-local transfer popup did not open");
    auto *popup = ImGui::GetCurrentContext()->OpenPopupStack.back().Window;
    require(popup, "Node-local transfer popup has no active window");
    ImGui::ActivateItemByID(popup->GetID("Assign color"));
    draw();
    topology::MedicalExplorationChecks::customize(view, {.04f, .08f, 1.f, .35f});
    ImGui::ClosePopupToLevel(0, true);
    checkPixels(leftPeak, rightPeak, true);
    topology::MedicalExplorationChecks::checkGraphColor(view, {.04f, .08f, 1.f});
    // "Only colored branches" lives next to the colour list in the bottom panel.
    ImGui::ActivateItemByID(controls->GetID("Only colored branches"));
    draw();
    require(topology::MedicalExplorationChecks::coloredOnly(view), "'Only colored branches' did not enable");
    ImGui::ActivateItemByID(controls->GetID("Only colored branches"));
    draw();
    require(!topology::MedicalExplorationChecks::coloredOnly(view), "'Only colored branches' did not disable");
    // With a selection and a coloured branch every control fits: no scrolling in the bottom panel.
    draw();
    draw();
    controls = ImGui::FindWindowByName("CT controls");
    require(controls && controls->ScrollMax.y <= 0, "The CT controls panel needs scrolling");
    // Slice view: without an analysis field the denoised view is unavailable.
    require(!topology::MedicalExplorationChecks::hasAnalysisField(view), "Fixture unexpectedly has an analysis field");
    topology::MedicalExplorationChecks::forceSliceDenoised(view, true);
    require(!topology::MedicalExplorationChecks::sliceDenoised(view),
            "The slice showed a denoised field that does not exist");
    topology::MedicalExplorationChecks::forceSliceDenoised(view, false);
    topology::MedicalExplorationChecks::pretendAnalysisField(view, true);
    draw();
    ImGui::ActivateItemByID(controls->GetID("Denoised"));
    draw();
    require(topology::MedicalExplorationChecks::sliceDenoised(view), "The 'Denoised' slice button did not switch the view");
    ImGui::ActivateItemByID(controls->GetID("Original"));
    draw();
    require(!topology::MedicalExplorationChecks::sliceDenoised(view), "The 'Original' slice button did not switch back");
    topology::MedicalExplorationChecks::pretendAnalysisField(view, false);
    draw();
    topology::MedicalExplorationChecks::allowTrunk(view, true); // Explicit trunk action.
    click(rightPeak);
    topology::MedicalExplorationChecks::allowTrunk(view, false);
    checkPixels(rightPeak, leftPeak, false, true); // The left branch keeps its blue.
    click(leftPeak);
    checkPixels(leftPeak, rightPeak, true);
    require(!ImGui::FindWindowByName("Trilinear branches / analysis box"),
            "Selecting a node opened the retired branch editor");
    topology::MedicalExplorationChecks::visitBasins(view, draw);
    checkPixels(leftPeak, rightPeak, true);
    std::cout << "PASS exact graph selection, DVR and CT slice highlighting, and material persistence across basin review\n";
  } catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
