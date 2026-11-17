#include "topology/app/Gui.hpp"
#include "topology/app/MedicalView.hpp"
#include "topology/graphics/Window.hpp"
#include <imgui.h>
#include <imgui_internal.h>
#include <chrono>
#include <algorithm>
#include <iostream>
#include <string>
#include <stdexcept>
#include <cstdlib>
#include <fstream>

namespace topology {
struct MedicalExplorationChecks {
  using AppearanceSnapshot = std::pair<BranchTransfer, VolumeRenderSettings>;
  static AppearanceSnapshot separationEvidence(MedicalView &view, unsigned a, unsigned b, bool reverse) {
    AppearanceSnapshot saved{*view.branchTransfer_, view.renderSettings_};
    view.select(-1);
    view.sliceRegion_.reset();
    view.labelSlice_.reset();
    view.regionOwners_.clear();
    view.updateRegionHighlights();
    view.band_ = false;
    view.segmentationGuide_.enabled = false;
    view.topologyRendering_ = true;
    view.renderSettings_.adaptiveQuality = false; // Fixed P0 step, not a transient interaction frame.
    view.branchTransfer_->representative = view.branches_->representatives(0);
    for (auto &tf : view.branchTransfer_->overrides) {
      tf = TransferFunction{};
      for (auto &point : tf->points) point = glm::vec4(0);
    }
    for (auto &point : view.branchTransfer_->overrides[a]->points)
      point = {1, 0, 0, reverse ? 0.f : .5f};
    for (auto &point : view.branchTransfer_->overrides[b]->points)
      point = {0, 0, 1, reverse ? .5f : 0.f};
    view.volumeRenderer_.branchTransfer(*view.exploration_, *view.branchTransfer_);
    return saved;
  }
  static void restoreTransfers(MedicalView &view, const AppearanceSnapshot &saved) {
    *view.branchTransfer_ = saved.first;
    view.renderSettings_ = saved.second;
    view.volumeRenderer_.branchTransfer(*view.exploration_, *view.branchTransfer_);
  }
  static unsigned prepareLocalTransfer(MedicalView &view, glm::ivec2 seed) {
    view.showBranches_ = false;
    view.regionalWorkflow_ = true;
    view.slice_ = 1;
    view.linkSlicePoint(seed);
    const auto id = view.exploration_->nativeBranch.at(view.organ_.index(glm::ivec3(seed, 1)));
    view.editingTransferBranch_ = int(id);
    return id;
  }
  static bool hasLocalTransfer(const MedicalView &view, unsigned branch) {
    const auto &tf = view.branchTransfer_->overrides.at(branch);
    return tf && tf->domain;
  }
  static glm::vec4 material(const MedicalView &view, unsigned branch, float hu) {
    const int source = view.branchTransfer_->source(branch, *view.branches_);
    const auto &tf = source < 0 ? view.transfer_ : *view.branchTransfer_->overrides[source];
    return tf.sampleScalar(hu, view.topologyCenter_, view.topologyWidth_);
  }
  static void verifyTreeEditingKeepsSlice(MedicalView &view, unsigned branch) {
    view.slice_ = 0; // Deliberately different from the extremum's native slice.
    view.selectBranch(branch);
    if (view.slice_ != 0 || view.editingTransferBranch_ != int(branch))
      throw std::runtime_error("Tree selection moved CT reference or failed to set the TF target");
    view.slice_ = 1;
  }
  static unsigned groupLocalTarget(MedicalView &view, unsigned a, unsigned b) {
    const unsigned child = view.branches_->branches[a].parent >= 0 ? a : b;
    view.branchTransfer_->representative = view.branches_->representatives(1e20f);
    view.volumeRenderer_.branchTransfer(*view.exploration_, *view.branchTransfer_);
    view.filterGraph();
    view.editingTransferBranch_ = int(child);
    return child;
  }
  static void verifyExpandedLocalTarget(const MedicalView &view, unsigned child) {
    if (view.editingTransferBranch_ != int(child) ||
        view.branchTransfer_->representative[child] != child ||
        view.branchTransfer_->source(child, *view.branches_) != int(child))
      throw std::runtime_error("Restore detail did not reactivate the saved original local TF");
  }
  static unsigned prepareEditorEvidence(MedicalView &view, unsigned a, unsigned b, bool grouped) {
    view.select(-1);
    view.showBranches_ = true;
    view.topologyRendering_ = true;
    const unsigned child = view.branches_->branches[a].parent >= 0 ? a : b;
    const unsigned parent = view.branches_->branches[child].parent;
    for (auto &tf : view.branchTransfer_->overrides) {
      tf = TransferFunction{};
      for (auto &point : tf->points) point = glm::vec4(0);
    }
    for (auto &point : view.branchTransfer_->overrides[child]->points) point = {1, 0, 0, .5f};
    for (auto &point : view.branchTransfer_->overrides[parent]->points) point = {0, 0, 1, .1f};
    view.branchTransfer_->representative = view.branches_->representatives(grouped ? 1e20f : 0);
    view.editingTransferBranch_ = int(child);
    view.filterGraph();
    view.volumeRenderer_.branchTransfer(*view.exploration_, *view.branchTransfer_);
    return child;
  }
  static AppearanceSnapshot appearance(const MedicalView &view) {
    return {*view.branchTransfer_, view.renderSettings_};
  }
  static void closeBranchEditor(MedicalView &view) { view.showBranches_ = false; }
  static void prepareHierarchyRebuild(MedicalView &view, int criterion) {
    view.select(-1);
    view.showBranches_ = false;
    view.trilinearConstruction_ = criterion;
    // A numeric ID may exist in both hierarchies without denoting the same zone.
    view.branchTransfer_->remember(0);
    view.branchTransfer_->overrides[0] = TransferFunction{};
    view.editingTransferBranch_ = 0;
  }
  static void verifyHierarchyRebuild(const MedicalView &view, int criterion,
      const std::vector<float> &original, int slice) {
    if (int(view.exploration_->constructionCriterion) != criterion ||
        view.organ_.density != original || view.analysisSource_->density != original ||
        view.slice_ != slice || view.selectedBranch_ != -1 ||
        view.editingTransferBranch_ != -1 || !view.branchTransfer_->history.empty() ||
        std::any_of(view.branchTransfer_->overrides.begin(), view.branchTransfer_->overrides.end(),
            [](const auto &tf) { return bool(tf); }))
      throw std::runtime_error("Hierarchy rebuild reused old branch styles/IDs or changed original CT");
  }
  static std::vector<float> nativeHu(const MedicalView &view) { return view.organ_.density; }
  static void verifyRebuildNotStarted(const MedicalView &view) {
    if (view.pending_.valid() || !view.branchTransfer_->overrides[0] ||
        view.branchTransfer_->history.empty())
      throw std::runtime_error("Rebuild discarded local edits before explicit confirmation");
  }
  static void verifyLocalRecovery(MedicalView &view, unsigned a, unsigned b) {
    const auto before = view.organ_.density;
    const auto slice = view.slice_;
    const auto selected = view.regionSelection_.mask;
    const auto representatives = view.branchTransfer_->representative;
    view.branchTransfer_->representative = view.branches_->representatives(1e20f);
    view.filterGraph();
    view.branchTransfer_->representative = representatives;
    view.filterGraph();
    if (!hasLocalTransfer(view, a) || !hasLocalTransfer(view, b) ||
        view.organ_.density != before || view.slice_ != slice || view.regionSelection_.mask != selected)
      throw std::runtime_error("Inline TF editing/detail recovery changed HU, CT slice or selection");
  }
  static void verifyMedicalBaseline(const MedicalView &view) {
    const auto expected = VolumeRenderSettings::anatomical();
    const auto &actual = view.renderSettings_;
    if (actual.shading != expected.shading || actual.jitter != expected.jitter ||
        actual.smoothNormals != expected.smoothNormals || actual.smoothMask != expected.smoothMask ||
        actual.linearCompositing != expected.linearCompositing || actual.ambient != expected.ambient ||
        actual.stepVoxels != .5f || actual.shadows || actual.ambientOcclusion ||
        view.center_ != 40 || view.width_ != 400 || view.opacity_ != 1 ||
        view.transfer_.points != TransferFunction::softTissue().points)
      throw std::runtime_error("Removing medical quality controls changed the baseline appearance");
    if (view.trilinear_) {
      for (unsigned i = 0; i < view.graph_.nodes.size(); ++i) {
        const auto &value = view.trilinear_->nodes[i].value;
        const float hu = float(value.a.convert_to<long double>() +
            value.b.convert_to<long double>()*std::sqrt(value.d.convert_to<long double>()));
        if (view.graph_.nodes[i].position.y != hu)
          throw std::runtime_error("Medical 2D graph displays ordering ranks as HU");
      }
    }
  }
  static void studyChecks(MedicalView &view, const std::filesystem::path &directory) {
    const auto original = view.organ_.density;
    view.labelSlice_.reset();
    view.sliceRegion_ = SliceRegion{glm::ivec3(0), view.organ_.dimensions - 1};
    view.linkSliceRegion();
    std::vector<unsigned> linked;
    for (unsigned i = 0; i < view.regionOwners_.size(); ++i) if (view.regionOwners_[i]) linked.push_back(i);
    view.editRegionSelection(linked, RegionEdit::Replace, RegionScope::Own);
    const auto unionMask = view.studySelectionMask();
    view.setStudySeed(glm::ivec3(3, 1, 1) - view.organ_.offset);
    view.referenceLabel_ = 2;
    view.buildStudyReference();
    if (view.studySelectionMask() != unionMask || view.studyReference_->sourceIds.size() != 1)
      throw std::runtime_error("Building study reference changed selection or did not use full 3D label component");
    view.captureStudyRow();
    view.studyHuLow_ = view.studyHuHigh_ = 100;
    view.studyTrialStart_ = ImGui::GetTime(); view.studyEdits_ = 0;
    view.applyStudyBaseline(false);
    const auto global = view.studySelectionMask();
    if (std::count(global.begin(), global.end(), uint8_t(1)) != 2)
      throw std::runtime_error("GUI HU comparator selected wrong samples");
    view.studyHuLow_ = 999; // Unapplied input must not corrupt recorded parameters.
    view.captureStudyRow();
    const auto &record = view.studyRecords_.back();
    if (record.protocol.huLow != 100 || record.metrics.selected != 2 ||
        record.metrics.intersection != 1 || record.metrics.outside() != 1 ||
        !record.protocol.elapsedSeconds || record.protocol.selectionEdits != 1)
      throw std::runtime_error("Study capture lost applied parameters, metrics or trial instrumentation");
    view.studyHuLow_ = 100; view.applyStudyBaseline(true);
    view.captureStudyRow();
    if (view.studyRecords_.back().metrics.selected != 1 || view.studyRecords_.back().metrics.dice != 1)
      throw std::runtime_error("Connected baseline did not isolate the seeded fixture");
    const auto connected = view.studySelectionMask();
    view.filterGraph();
    if (!view.studyBaselineActive_ || view.studySelectionMask() != connected)
      throw std::runtime_error("Drawing filter cleared active study comparator");
    view.applyRegionSelection();
    if (view.studySelectionMask() != unionMask || view.organ_.density != original ||
        view.studyRecords_[view.studyRecords_.size() - 2].metrics.selected != 2)
      throw std::runtime_error("Comparator switching changed topology snapshot or captured rows");
    const auto path = exportMedicalStudy(view.studyRecords_, directory);
    if (!std::filesystem::exists(path / "results.csv") || !std::filesystem::exists(path / "results.json"))
      throw std::runtime_error("Study UI session could not be exported");
    view.showStudy_ = true;
  }
  static void closeStudy(MedicalView &view) { view.showStudy_ = false; view.select(-1); }
  static std::size_t switchStudyCase(MedicalView &view) {
    const auto rows = view.studyRecords_.size();
    view.loadStudyCase(9);
    return rows;
  }
  static void verifyCaseSwitch(MedicalView &view, std::size_t rows) {
    if (!view.source_ || view.source_->caseNumber != 9 || view.studyReference_ || view.studySeed_ ||
        view.studyRecords_.size() != rows)
      throw std::runtime_error("Case switch reused another patient's reference or lost captured rows");
  }
  static void legacy(MedicalView &view) { view.regionalWorkflow_ = false; view.select(-1); }
  static void graphVisible(MedicalView &view, bool visible) { view.showGraph_ = visible; }
  static void regionSeed(MedicalView &view) {
    view.select(-1);
    view.regionalWorkflow_ = true;
    view.regionScope_ = 0;
    view.slice_ = 1;
    view.openExploration_ = false;
  }
  static void verifyUnion(MedicalView &view) {
    if (!view.regionSelectionActive_ || !view.selectedRegionSamples_)
      throw std::runtime_error("Region checkbox did not create a joint selection: active=" +
          std::to_string(view.regionSelectionActive_) + " IDs=" + std::to_string(view.selectedRegionIds_.size()) +
          " samples=" + std::to_string(view.selectedRegionSamples_));
    const auto originalDensity = view.organ_.density, originalScalar = view.organ_.scalar;
    const auto nodeCount = view.graph_.nodes.size(), edgeCount = view.graph_.edges.size();
    const int referenceSlice = view.slice_;
    view.labelSlice_.reset();
    view.sliceRegion_ = SliceRegion{glm::ivec3(0), view.organ_.dimensions - 1};
    view.linkSliceRegion();
    std::vector<unsigned> linked;
    for (unsigned i = 0; i < view.regionOwners_.size(); ++i) if (view.regionOwners_[i]) linked.push_back(i);
    view.editRegionSelection(linked, RegionEdit::Replace, RegionScope::Own);
    if (view.selectedRegionSamples_ != view.organ_.count)
      throw std::runtime_error("Joint selection lost/double-counted native samples");
    const auto saved = view.regionSelection_.mask;
    if (view.branches_) {
      const auto representatives = view.branchTransfer_->representative;
      view.branchTransfer_->representative = view.branches_->representatives(1e20f);
      if (view.trilinear_)
        view.volumeRenderer_.branchTransfer(*view.exploration_, *view.branchTransfer_);
      else view.volumeRenderer_.branchTransfer(*view.segmentation_, *view.branches_, *view.branchTransfer_);
      view.filterGraph();
      if (view.regionSelection_.mask != saved || !view.regionSelectionActive_)
        throw std::runtime_error("Grouping changed original-ID selection");
      // Full subtree selection explicitly includes native-free branches, too.
      std::vector<unsigned> roots;
      for (unsigned i = 0; i < view.branches_->branches.size(); ++i)
        if (view.branches_->branches[i].parent < 0) roots.push_back(i);
      view.editRegionSelection(roots, RegionEdit::Replace, RegionScope::Subtree);
      if (view.selectedRegionIds_.size() != view.branches_->branches.size() ||
          view.selectedRegionSamples_ != view.organ_.count)
        throw std::runtime_error("Subtree omitted branches or samples");
      view.branchTransfer_->representative = representatives;
      if (view.trilinear_)
        view.volumeRenderer_.branchTransfer(*view.exploration_, *view.branchTransfer_);
      else view.volumeRenderer_.branchTransfer(*view.segmentation_, *view.branches_, *view.branchTransfer_);
      view.filterGraph();
    } else {
      const auto minimum = view.minimumSize_;
      view.minimumSize_ = 512;
      view.filterGraph();
      if (view.regionSelection_.mask != saved || view.selectedRegionSamples_ != view.organ_.count)
        throw std::runtime_error("Drawing filter changed union membership");
      view.minimumSize_ = minimum; view.filterGraph();
      std::vector<uint8_t> gpu(view.organ_.mask.size());
      glActiveTexture(GL_TEXTURE1); glPixelStorei(GL_PACK_ALIGNMENT, 1);
      glGetTexImage(GL_TEXTURE_3D, 0, GL_RED, GL_UNSIGNED_BYTE, gpu.data());
      glActiveTexture(GL_TEXTURE0);
      if (std::count(gpu.begin(), gpu.end(), uint8_t(2)) != int(view.organ_.count))
        throw std::runtime_error("GPU union mask does not match deduplicated selection");
    }
    const auto beforeRemoval = view.regionSelection_.mask;
    const auto remove = view.selectedRegionIds_.front();
    view.editRegionSelection({remove}, RegionEdit::Remove, RegionScope::Own);
    if (view.regionSelection_.mask[remove]) throw std::runtime_error("Region removal ignored");
    if (!view.regionSelection_.undo()) throw std::runtime_error("Region edit undo unavailable");
    view.applyRegionSelection();
    if (view.regionSelection_.mask != beforeRemoval || view.slice_ != referenceSlice ||
        view.organ_.density != originalDensity || view.organ_.scalar != originalScalar ||
        view.graph_.nodes.size() != nodeCount || view.graph_.edges.size() != edgeCount)
      throw std::runtime_error("Union/undo changed field, graph or reference CT slice");
    view.renderSettings_.contextOpacity = .15f;
  }
  static unsigned open(MedicalView &view) {
    legacy(view);
    view.select(-1);
    view.openExploration_ = true;
    return view.regionMatches_.front();
  }
  static void mapperOverlap(MedicalView &view) {
    OrganVolume volume;
    volume.dimensions = {3, 1, 1};
    volume.density = volume.scalar = {0, 50, 100};
    volume.mask = {1, 1, 1}; volume.count = 3;
    volume.minimum = 0; volume.maximum = 100;
    view.organ_ = volume;
    view.graph_ = volumeMapper(volume, 4, .35f);
    view.regionOwners_.clear();
    view.sliceRegion_.reset();
    view.labelSlice_.reset();
    view.volumeRenderer_.upload(volume);
    view.slice_ = 0;
    showAll(view);
    view.linkSlicePoint({1, 0});
    if (view.regionMatches_.size() != 2 || view.selectedElement() != -1)
      throw std::runtime_error("Overlapping Mapper point must list both memberships without guessing an owner");
    verifyMatches(view);
    const auto owners = view.regionOwners_;
    view.minimumSize_ = 512; view.filterGraph();
    if (view.linkedSliceMatches() != 0 || view.regionOwners_ != owners)
      throw std::runtime_error("Drawing filter changed the original linked memberships");
    showAll(view);
    if (view.linkedSliceMatches() != 2) throw std::runtime_error("Show all nodes did not restore overlapping matches");
  }
  static void showAll(MedicalView &view) {
    view.minimumSize_ = 0;
    view.filterGraph();
  }
  static void verifyMatches(MedicalView &view) {
    const auto density = view.organ_.density;
    const auto scalar = view.organ_.scalar;
    const auto nodeCount = view.graph_.nodes.size(), edgeCount = view.graph_.edges.size();
    if (view.regionMatches_.empty()) throw std::runtime_error("Exploration has no selectable matches");
    const auto referenceSlice = view.slice_;
    for (const auto id : view.regionMatches_) {
      view.selectExplorationElement(id);
      if (view.selectedElement() != int(id) || view.slice_ != referenceSlice)
        throw std::runtime_error("Linked selection lost its native ID or reference CT slice");
      if (!view.branches_) {
        bool intersects = false;
        auto expectedMask = view.organ_.mask;
        for (const auto member : view.graph_.nodes[id].members) {
          const auto p = view.organ_.coordinates(member);
          intersects |= view.labelSlice_ ? view.labelSlice_->contains(p) : view.sliceRegion_->contains(p);
          expectedMask.at(member) = 2;
        }
        if (!intersects) throw std::runtime_error("Selected node does not intersect the linked native samples");
        std::vector<uint8_t> gpuMask(expectedMask.size());
        GLint activeTexture, packAlignment;
        glGetIntegerv(GL_ACTIVE_TEXTURE, &activeTexture);
        glGetIntegerv(GL_PACK_ALIGNMENT, &packAlignment);
        glActiveTexture(GL_TEXTURE1);
        glPixelStorei(GL_PACK_ALIGNMENT, 1);
        glGetTexImage(GL_TEXTURE_3D, 0, GL_RED, GL_UNSIGNED_BYTE, gpuMask.data());
        glPixelStorei(GL_PACK_ALIGNMENT, packAlignment);
        glActiveTexture(activeTexture);
        if (gpuMask != expectedMask) throw std::runtime_error("DVR selection mask differs from the algorithm's native membership");
      }
      const auto neighbors = view.explorationNeighbors();
      if (!view.branches_) {
        std::vector<unsigned> expected;
        for (const auto &edge : view.graph_.edges) {
          if (edge.from == id) expected.push_back(edge.to);
          if (edge.to == id) expected.push_back(edge.from);
        }
        std::sort(expected.begin(), expected.end());
        expected.erase(std::unique(expected.begin(), expected.end()), expected.end());
        if (neighbors != expected) throw std::runtime_error("Explorer invented or omitted a graph connection");
      }
      for (const auto neighbor : neighbors) {
        view.selectExplorationElement(neighbor);
        if (view.selectedElement() != int(neighbor) || view.slice_ != referenceSlice)
          throw std::runtime_error("Connected-element navigation lost the reference CT slice");
      }
      view.selectExplorationElement(id);
    }
    if (density != view.organ_.density || scalar != view.organ_.scalar ||
        nodeCount != view.graph_.nodes.size() || edgeCount != view.graph_.edges.size())
      throw std::runtime_error("Exploration changed the native field or original graph");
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
    topology::MedicalView view(argv[1], 1, 0, 5, -1, false, 20, true, true);
    const auto frame = [&](bool openDomain = false, bool openGuides = false, bool openHybrid = false,
                           const char *capture = nullptr) {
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
      if (openHybrid) {
        ImGui::Begin("CT controls");
        ImGui::OpenPopup("Hybrid surfaces and volume");
        ImGui::End();
      }
      int width, height;
      glfwGetFramebufferSize(window.handle(), &width, &height);
      glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
      view.frame(width, height);
      gui.render();
      if (capture) {
        std::vector<unsigned char> pixels(std::size_t(width)*height*3);
        GLint alignment = 0;
        glGetIntegerv(GL_PACK_ALIGNMENT, &alignment);
        glPixelStorei(GL_PACK_ALIGNMENT, 1);
        glReadPixels(0, 0, width, height, GL_RGB, GL_UNSIGNED_BYTE, pixels.data());
        glPixelStorei(GL_PACK_ALIGNMENT, alignment);
        std::ofstream image(capture, std::ios::binary);
        image << "P6\n" << width << ' ' << height << "\n255\n";
        for (int y = height - 1; y >= 0; --y)
          image.write(reinterpret_cast<const char *>(pixels.data() + std::size_t(y)*width*3), width*3);
        require(bool(image), "Could not preserve Weber UI capture");
      }
      glfwSwapBuffers(window.handle());
    };
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(20);
    while (!view.ready() && std::chrono::steady_clock::now() < deadline) {
      frame();
      require(view.error().empty(), view.error().c_str());
    }
    require(view.ready(), "CT preview did not become ready");
    topology::MedicalExplorationChecks::verifyMedicalBaseline(view);
    // Exercise actual ImGui buttons inside the normal regional popup. Select
    // original IDs from CT seeds; editing never turns a candidate into a union.
    glfwSetWindowSize(window.handle(), 1440, 960);
    const auto regionalPopup = [&]() -> ImGuiWindow * {
      for (auto *candidate : ImGui::GetCurrentContext()->Windows)
        if (candidate->Active && (candidate->Flags & ImGuiWindowFlags_Popup))
          return candidate;
      return nullptr;
    };
    const auto activateLocal = [&](unsigned branch, const char *label) {
      frame(); frame();
      auto *popup = regionalPopup();
      require(popup, "Inline local TF popup did not open");
      ImGui::SetScrollY(popup, popup->ScrollMax.y);
      frame(); frame();
      const int id = int(branch);
      const auto seed = ImHashData(&id, sizeof(id), popup->ID);
      ImGui::ActivateItemByID(ImHashStr(label, 0, seed));
      frame(); frame();
    };
    const auto localA = topology::MedicalExplorationChecks::prepareLocalTransfer(view, {1, 1});
    activateLocal(localA, "Create local TF");
    require(topology::MedicalExplorationChecks::hasLocalTransfer(view, localA),
            "CT candidate could not create a local TF inside the regional explorer");
    const auto localB = topology::MedicalExplorationChecks::prepareLocalTransfer(view, {3, 1});
    require(localB != localA, "UI CT seeds merged disconnected equal-HU peaks");
    activateLocal(localB, "Create local TF");
    require(topology::MedicalExplorationChecks::hasLocalTransfer(view, localB),
            "Second CT candidate could not keep its own local TF");
    const auto beforeA = topology::MedicalExplorationChecks::material(view, localA, 75);
    const auto beforeB = topology::MedicalExplorationChecks::material(view, localB, 75);
    activateLocal(localB, "Make transparent");
    require(topology::MedicalExplorationChecks::material(view, localB, 75).w == 0 &&
                topology::MedicalExplorationChecks::material(view, localA, 75) == beforeA,
            "Quick transparency failed or changed another region's material");
    activateLocal(localB, "Undo last local TF edit");
    require(topology::MedicalExplorationChecks::material(view, localB, 75) == beforeB,
            "Quick transparency undo did not restore the local material");
    activateLocal(localB, "Inherit TF");
    require(!topology::MedicalExplorationChecks::hasLocalTransfer(view, localB),
            "Inline inherit did not remove the override");
    activateLocal(localB, "Undo last local TF edit");
    topology::MedicalExplorationChecks::verifyLocalRecovery(view, localA, localB);
    const auto grouped = topology::MedicalExplorationChecks::groupLocalTarget(view, localA, localB);
    activateLocal(grouped, "Restore original detail");
    topology::MedicalExplorationChecks::verifyExpandedLocalTarget(view, grouped);
    topology::MedicalExplorationChecks::verifyTreeEditingKeepsSlice(view, localB);
    for (int escape = 0; escape < 2; ++escape) {
      ImGui::GetIO().AddKeyEvent(ImGuiKey_Escape, true); frame();
      ImGui::GetIO().AddKeyEvent(ImGuiKey_Escape, false); frame();
    }
    std::cout << "PASS inline CT candidate local TF creation, inherit, undo and detail recovery\n";
    if (const char *directory = std::getenv("TOPOLOGY_WEBER_CAPTURE_DIR")) {
      const std::filesystem::path output(directory);
      std::filesystem::create_directories(output);
      const auto saved = topology::MedicalExplorationChecks::separationEvidence(view, localA, localB, false);
      frame(); frame();
      frame(false, false, false, (output / "a-red-b-transparent.ppm").string().c_str());
      topology::MedicalExplorationChecks::separationEvidence(view, localA, localB, true);
      frame(); frame();
      frame(false, false, false, (output / "a-transparent-b-blue.ppm").string().c_str());
      topology::MedicalExplorationChecks::restoreTransfers(view, saved);
      std::cout << "Weber unselected material captures: " << output << '\n';
    }
    const auto editorAppearance = topology::MedicalExplorationChecks::appearance(view);
    for (bool grouped : {false, true}) {
      const auto branch = topology::MedicalExplorationChecks::prepareEditorEvidence(view, localA, localB, grouped);
      frame(); frame();
      auto *editor = ImGui::FindWindowByName("Trilinear branches / analysis box");
      require(editor && editor->Active, "Local TF editor is missing");
      const int id = int(branch);
      const auto seed = ImHashData(&id, sizeof(id), editor->ID);
      editor->StateStorage.SetInt(ImHashStr("TF preview / tree HU axis", 0, seed), 1);
      for (const auto size : {ImVec2(1000, 760), ImVec2(1440, 960)}) {
        glfwSetWindowSize(window.handle(), int(size.x), int(size.y));
        ImGui::SetWindowSize(editor, {size.x < 1100 ? 340.f : 530.f, size.y - 190});
        ImGui::SetWindowPos(editor, {size.x - editor->Size.x - 12, 174});
        ImGui::SetScrollY(editor, 0);
        frame(); frame(); frame();
        const auto display = ImGui::GetIO().DisplaySize;
        require(editor->Pos.x >= 0 && editor->Pos.y >= 0 &&
                    editor->Pos.x + editor->Size.x <= display.x &&
                    editor->Pos.y + editor->Size.y <= display.y && editor->ScrollMax.x == 0,
                ("Local TF state/preview controls overflow compact viewport: pos=" +
                    std::to_string(editor->Pos.x) + "," + std::to_string(editor->Pos.y) +
                    " size=" + std::to_string(editor->Size.x) + "," + std::to_string(editor->Size.y) +
                    " scroll-x=" + std::to_string(editor->ScrollMax.x) +
                    " content-x=" + std::to_string(editor->ContentSize.x)).c_str());
      }
      if (const char *directory = std::getenv("TOPOLOGY_WEBER_CAPTURE_DIR")) {
        const auto name = grouped ? "grouped-local-tf.ppm" : "local-tf-editor.ppm";
        frame(false, false, false, (std::filesystem::path(directory) / name).string().c_str());
      }
    }
    topology::MedicalExplorationChecks::restoreTransfers(view, editorAppearance);
    topology::MedicalExplorationChecks::closeBranchEditor(view);
    std::cout << "PASS local/rendered TF preview and compact editor bounds in own/grouped states\n";
    topology::MedicalExplorationChecks::legacy(view);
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
      frame(false, false, true); frame(); frame();
      ImGuiWindow *hybrid = nullptr;
      for (auto *candidate : context.Windows)
        if (candidate->Active && (candidate->Flags & ImGuiWindowFlags_Popup)) hybrid = candidate;
      if (hybrid) std::cout << "Hybrid popup: " << hybrid->Pos.x << ',' << hybrid->Pos.y
                            << " size " << hybrid->Size.x << ',' << hybrid->Size.y
                            << " horizontal scroll " << hybrid->ScrollMax.x << '\n';
      require(hybrid && hybrid->Pos.x >= 0 && hybrid->Pos.y >= 0 &&
                  hybrid->Pos.x + hybrid->Size.x <= display.x &&
                  hybrid->Pos.y + hybrid->Size.y <= display.y && hybrid->ScrollMax.x == 0,
              "Hybrid popup escaped viewport or overflowed");
      if (topology::HybridSurfaceRenderer::supported()) {
        auto &input = ImGui::GetIO();
        input.AddMousePosEvent(hybrid->Pos.x + 18, hybrid->Pos.y + 18); frame();
        input.AddMouseButtonEvent(0, true); frame();
        input.AddMouseButtonEvent(0, false); frame();
        require(view.hybridEnabled() && view.hybridTriangles() > 0,
                "Hybrid UI did not enable registered dataset surfaces");
        require(glGetError() == GL_NO_ERROR, "Hybrid UI rendering caused an OpenGL error");
        input.AddMouseButtonEvent(0, true); frame();
        input.AddMouseButtonEvent(0, false); frame();
        require(!view.hybridEnabled(), "Hybrid UI did not restore standard DVR");
      }
      ImGui::GetIO().AddKeyEvent(ImGuiKey_Escape, true); frame();
      ImGui::GetIO().AddKeyEvent(ImGuiKey_Escape, false); frame();
    }
    std::cout << "PASS ROI/guide/hybrid popup bounds, hybrid toggle, scene layering and dismissal\n";
    const auto display = ImGui::GetIO().DisplaySize;
    // Keep the floating editor from intercepting the slice gesture.
    ImGui::SetWindowPos("Trilinear branches / analysis box", {display.x - 540, 174});
    frame();
    const float left = (display.x - 36) * .52f;
    const float content = std::max(120.f, display.y - 405);
    const ImVec2 center(12 + left * .5f, 174 + content * .59f + 8 + (content * .41f - 8) * .5f);
    auto &io = ImGui::GetIO();
    const auto enableGuides = [&](const auto &draw) {
      draw(true); draw(false); draw(false);
      ImGuiWindow *popup = nullptr;
      for (auto *candidate : ImGui::GetCurrentContext()->Windows)
        if (candidate->Active && (candidate->Flags & ImGuiWindowFlags_Popup)) popup = candidate;
      require(popup != nullptr, "Guides popup did not open for tumor linking");
      io.AddMousePosEvent(popup->Pos.x + 18, popup->Pos.y + 18); draw(false);
      io.AddMouseButtonEvent(0, true); draw(false);
      io.AddMouseButtonEvent(0, false); draw(false);
      io.AddKeyEvent(ImGuiKey_Escape, true); draw(false);
      io.AddKeyEvent(ImGuiKey_Escape, false); draw(false);
    };
    const auto guidedClick = [&](const auto &draw, glm::ivec2 sample) {
      const float correction = (left / (content*.41f - 8)) / (5.f/3.f);
      const auto uv = topology::sliceScreenUv((glm::vec2(sample)+.5f)/glm::vec2(5,3), correction);
      io.AddMousePosEvent(12 + uv.x*left, 174 + content*.59f + 8 + (1-uv.y)*(content*.41f-8));
      draw(); draw();
      io.AddKeyEvent(ImGuiMod_Ctrl, true); io.AddMouseButtonEvent(0, true); draw();
      io.AddMouseButtonEvent(0, false); draw();
      io.AddKeyEvent(ImGuiMod_Ctrl, false); draw();
    };
    const auto checkExplorer = [&](topology::MedicalView &target, const auto &draw) {
      const auto first = topology::MedicalExplorationChecks::open(target);
      const int referenceSlice = target.currentSlice();
      draw(); draw(); draw();
      ImGuiWindow *popup = nullptr, *matches = nullptr;
      for (auto *candidate : ImGui::GetCurrentContext()->Windows) {
        if (!candidate->Active) continue;
        if (candidate->Flags & ImGuiWindowFlags_Popup) popup = candidate;
        if ((candidate->Flags & ImGuiWindowFlags_ChildWindow) &&
            std::string(candidate->Name).find("Linked elements") != std::string::npos) matches = candidate;
      }
      require(popup && matches && popup->Pos.x >= 0 && popup->Pos.y >= 0 &&
                  popup->Pos.x + popup->Size.x <= display.x &&
                  popup->Pos.y + popup->Size.y <= display.y && popup->ScrollMax.x == 0,
              "Shared explorer escaped viewport or did not list linked elements");
      io.AddMousePosEvent(matches->Pos.x + 30, matches->Pos.y + 12); draw();
      io.AddMouseButtonEvent(0, true); draw();
      io.AddMouseButtonEvent(0, false); draw();
      require(target.selectedElement() == int(first) && target.currentSlice() == referenceSlice,
              "Shared explorer list did not select its exact first element / preserve CT slice");
      // With keyboard navigation, Escape first leaves a focused child list;
      // a second press dismisses its parent popup.
      for (int escape = 0; escape < 2; ++escape) {
        io.AddKeyEvent(ImGuiKey_Escape, true); draw();
        io.AddKeyEvent(ImGuiKey_Escape, false); draw();
      }
      require(ImGui::GetCurrentContext()->OpenPopupStack.Size == 0, "Explorer did not dismiss after leaving its child list");
    };
    const auto checkRegionUI = [&](topology::MedicalView &target, const auto &draw) {
      topology::MedicalExplorationChecks::regionSeed(target);
      const auto referenceSlice = target.currentSlice();
      const float correction = (left / (content*.41f - 8)) / (5.f/3.f);
      const auto seedUv = topology::sliceScreenUv((glm::vec2(1, 1)+.5f)/glm::vec2(5, 3), correction);
      io.AddMousePosEvent(12 + seedUv.x*left, 174 + content*.59f + 8 + (1-seedUv.y)*(content*.41f-8));
      draw(); draw();
      io.AddMouseButtonEvent(0, true); draw();
      io.AddMouseButtonEvent(0, false); draw();
      draw(); draw(); draw();
      ImGuiWindow *popup = nullptr, *candidates = nullptr;
      for (auto *candidate : ImGui::GetCurrentContext()->Windows) {
        if (!candidate->Active) continue;
        if (candidate->Flags & ImGuiWindowFlags_Popup) popup = candidate;
        if ((candidate->Flags & ImGuiWindowFlags_ChildWindow) &&
            std::string(candidate->Name).find("Region candidates") != std::string::npos) candidates = candidate;
      }
      require(popup && candidates && popup->Pos.x >= 0 && popup->Pos.y >= 0 &&
          popup->Pos.x + popup->Size.x <= display.x && popup->Pos.y + popup->Size.y <= display.y &&
          popup->ScrollMax.x == 0, "Region-first explorer escaped viewport or omitted candidates");
      io.AddMousePosEvent(candidates->DC.CursorStartPos.x + 8, candidates->DC.CursorStartPos.y + 8); draw();
      io.AddMouseButtonEvent(0, true); draw();
      io.AddMouseButtonEvent(0, false); draw();
      require(target.currentSlice() == referenceSlice, "Region checkbox moved CT slice");
      topology::MedicalExplorationChecks::verifyUnion(target);
      topology::MedicalExplorationChecks::graphVisible(target, false);
      draw(); draw();
      require(target.currentSlice() == referenceSlice, "Hiding secondary graph changed reference slice");
      topology::MedicalExplorationChecks::graphVisible(target, true);
      glfwSetWindowSize(window.handle(), 1000, 760);
      draw(); draw(); draw();
      const auto compact = ImGui::GetIO().DisplaySize;
      require(popup->Pos.x >= 0 && popup->Pos.y >= 0 &&
          popup->Pos.x + popup->Size.x <= compact.x && popup->Pos.y + popup->Size.y <= compact.y &&
          popup->ScrollMax.x == 0, ("Region explorer does not fit compact viewport: " +
              std::to_string(popup->Pos.x) + "," + std::to_string(popup->Pos.y) + " size=" +
              std::to_string(popup->Size.x) + "," + std::to_string(popup->Size.y) +
              " scrollX=" + std::to_string(popup->ScrollMax.x)).c_str());
      glfwSetWindowSize(window.handle(), 1440, 960);
      draw(); draw(); draw();
      draw();
      for (int escape = 0; escape < 2; ++escape) {
        io.AddKeyEvent(ImGuiKey_Escape, true); draw();
        io.AddKeyEvent(ImGuiKey_Escape, false); draw();
      }
      require(ImGui::GetCurrentContext()->OpenPopupStack.Size == 0, "Region explorer failed to dismiss");
      topology::MedicalExplorationChecks::legacy(target);
      require(glGetError() == GL_NO_ERROR, "Region union caused OpenGL error");
    };
    const auto checkStudyUI = [&](topology::MedicalView &target, const auto &draw) {
      topology::MedicalExplorationChecks::studyChecks(target, std::filesystem::path(argv[1]) / "study-results");
      draw(); draw(); draw(); draw(); // Settle first-appearance scrollbar sizing.
      auto *study = ImGui::FindWindowByName("Selection validation");
      if (study && study->ScrollMax.x != 0)
        std::cerr << "Study width " << study->Size.x << " inner " << study->InnerRect.GetWidth()
                  << " content " << study->ContentSize.x << " tip width "
                  << ImGui::CalcTextSize("Inputs apply only when a comparator button is pressed.").x
                  << " checkbox width " << ImGui::CalcTextSize("I used annotations/metrics to tune selection").x << '\n';
      require(study && study->Active && study->ScrollMax.x == 0,
          ("Study controls missing or overflowing horizontally: " + std::to_string(study ? study->ScrollMax.x : -1)).c_str());
      glfwSetWindowSize(window.handle(), 1000, 760);
      draw(); draw(); draw();
      const auto compact = ImGui::GetIO().DisplaySize;
      require(study->Pos.x >= 0 && study->Pos.y >= 0 && study->Pos.x + study->Size.x <= compact.x &&
          study->Pos.y + study->Size.y <= compact.y, "Study window escaped compact viewport");
      glfwSetWindowSize(window.handle(), 1440, 960);
      draw(); draw();
      topology::MedicalExplorationChecks::closeStudy(target);
      draw();
    };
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
    guidedClick([&] { frame(); }, {3,1});
    require(view.linkedSliceLabel() == 0, "Hidden guides allowed annotation-based selection");
    enableGuides([&](bool open) { frame(false, open); });
    guidedClick([&] { frame(); }, {3,1});
    require(view.linkedSliceLabel() == 2 && view.linkedSliceSamples() == 1 && view.linkedSliceMatches() > 0,
            "Ctrl-click did not link the visible tumor label to native branches");
    topology::MedicalExplorationChecks::verifyMatches(view);
    checkExplorer(view, [&] { frame(); });
    guidedClick([&] { frame(); }, {0,0});
    require(view.linkedSliceLabel() == 2 && view.linkedSliceSamples() == 1,
            "Background click replaced a valid guided component");
    require(glGetError() == GL_NO_ERROR, "Guided component outline caused an OpenGL error");
    std::cout << "PASS guided tumor Ctrl-click, exact label membership and background rejection\n";
    checkRegionUI(view, [&] { frame(); });
    checkStudyUI(view, [&] { frame(); });
    const auto originalHu = topology::MedicalExplorationChecks::nativeHu(view);
    const auto originalSlice = view.currentSlice();
    for (int criterion : {1, 2, 0}) {
      topology::MedicalExplorationChecks::prepareHierarchyRebuild(view, criterion);
      frame(); frame();
      auto *controls = ImGui::FindWindowByName("CT controls");
      require(controls && controls->Active, "Main CT controls did not open");
      ImGui::ActivateItemByID(controls->GetID("Edit branch TFs..."));
      frame(); frame();
      auto *editor = ImGui::FindWindowByName("Trilinear branches / analysis box");
      require(editor && editor->Active, "Hierarchy construction editor did not open");
      editor->StateStorage.SetInt(editor->GetID("Build hierarchy (advanced)"), 1);
      frame(); frame();
      ImGui::SetScrollY(editor, editor->ScrollMax.y);
      frame(); frame();
      for (unsigned attempt = 0; attempt < (criterion == 1 ? 2u : 1u); ++attempt) {
        ImGui::ActivateItemByID(editor->GetID("Rebuild hierarchy..."));
        frame(); frame();
        auto *confirmation = ImGui::FindWindowByName("Confirm hierarchy rebuild");
        require(confirmation && confirmation->Active, "Rebuild confirmation did not open");
        topology::MedicalExplorationChecks::verifyRebuildNotStarted(view);
        const bool cancel = criterion == 1 && attempt == 0;
        ImGui::ActivateItemByID(confirmation->GetID(cancel ? "Keep current hierarchy"
                                                         : "Rebuild and discard local edits"));
        frame();
        if (cancel) topology::MedicalExplorationChecks::verifyRebuildNotStarted(view);
      }
      const auto until = std::chrono::steady_clock::now() + std::chrono::seconds(20);
      while (!view.ready() && std::chrono::steady_clock::now() < until) {
        frame(); require(view.error().empty(), view.error().c_str());
      }
      require(view.ready(), "Geometric hierarchy rebuild did not finish");
      topology::MedicalExplorationChecks::verifyHierarchyRebuild(view, criterion, originalHu, originalSlice);
      require(glGetError() == GL_NO_ERROR, "Rebuilt hierarchy failed to upload to the main renderer");
    }
    std::cout << "PASS real UI geometric hierarchy construction, informed TF reset and preserved CT\n";
    for (int mode = 0; mode < 5; ++mode) {
      topology::MedicalView other(argv[1], 1, 0, mode, -1);
      const auto otherFrame = [&](bool openGuides = false) {
        glfwPollEvents(); gui.beginFrame();
        if (openGuides) {
          ImGui::Begin("CT controls"); ImGui::OpenPopup("Dataset guides"); ImGui::End();
        }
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
      topology::MedicalExplorationChecks::legacy(other);
      topology::MedicalExplorationChecks::showAll(other);
      io.AddMousePosEvent(center.x, center.y); otherFrame(); otherFrame();
      io.AddKeyEvent(ImGuiMod_Shift, true); io.AddMouseButtonEvent(0, true); otherFrame();
      io.AddMousePosEvent(center.x + 10, center.y + 5); otherFrame();
      io.AddMouseButtonEvent(0, false); otherFrame();
      io.AddKeyEvent(ImGuiMod_Shift, false); otherFrame();
      require(other.linkedSliceMatches() > 0, "CT rectangle did not link discrete/PL node membership");
      enableGuides([&](bool open) { otherFrame(open); });
      guidedClick([&] { otherFrame(); }, {3,1});
      require(other.linkedSliceLabel() == 2 && other.linkedSliceSamples() == 1,
              "Guided tumor component failed in a discrete/PL viewer");
      topology::MedicalExplorationChecks::verifyMatches(other);
      checkExplorer(other, [&] { otherFrame(); });
      // Same real mouse gesture in the four non-contour modes, with no guide
      // dependency. It must expose all native memberships, not a fake owner.
      if (mode < 4) {
        io.AddMousePosEvent(center.x, center.y); otherFrame(); otherFrame();
        const int referenceSlice = other.currentSlice();
        io.AddMouseButtonEvent(1, true); otherFrame();
        io.AddMouseButtonEvent(1, false); otherFrame(); otherFrame();
        require(other.linkedSliceLabel() == 0 && other.linkedSliceMatches() > 0,
                "Right-click failed to link discrete node memberships");
        require(other.currentSlice() == referenceSlice, "Point query moved the reference CT slice");
        topology::MedicalExplorationChecks::verifyMatches(other);
        ImGuiWindow *matches = nullptr;
        for (auto *candidate : ImGui::GetCurrentContext()->Windows)
          if (candidate->Active && candidate->Flags & ImGuiWindowFlags_ChildWindow &&
              std::string(candidate->Name).find("Linked elements") != std::string::npos) matches = candidate;
        require(matches != nullptr, "Shared exploration popup did not list discrete matches");
        // Select a listed match through the UI as well as checking every ID.
        io.AddMousePosEvent(matches->Pos.x + 30, matches->Pos.y + 12); otherFrame();
        io.AddMouseButtonEvent(0, true); otherFrame();
        io.AddMouseButtonEvent(0, false); otherFrame();
        require(other.selectedElement() >= 0 && other.currentSlice() == referenceSlice,
                "Exploration list did not select a region while preserving the reference slice");
        for (int escape = 0; escape < 2; ++escape) {
          io.AddKeyEvent(ImGuiKey_Escape, true); otherFrame();
          io.AddKeyEvent(ImGuiKey_Escape, false); otherFrame();
        }
      }
      require(glGetError() == GL_NO_ERROR, "Discrete/PL linked rendering caused an OpenGL error");
      checkRegionUI(other, [&] { otherFrame(); });
      checkStudyUI(other, [&] { otherFrame(); });
      if (mode == 0) topology::MedicalExplorationChecks::mapperOverlap(other);
    }
    std::cout << "PASS CT rectangle linking across Mapper, merge, split, Reeb preview and PL\n";
    std::cout << "PASS six-mode linked selection, discrete CT picking, native membership and unchanged field/graph\n";
    std::cout << "PASS region-first unions, original-ID selection, descendants, subtraction, undo and stable CT across all modes\n";
    const auto savedRows = topology::MedicalExplorationChecks::switchStudyCase(view);
    const auto caseDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(20);
    while (!view.ready() && std::chrono::steady_clock::now() < caseDeadline) {
      frame(); require(view.error().empty(), view.error().c_str());
    }
    require(view.ready(), "New case did not load");
    topology::MedicalExplorationChecks::verifyCaseSwitch(view, savedRows);
    std::cout << "PASS study comparators, 3D reference, metrics/export and patient switch across six modes\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
