#include "topology/app/MedicalView.hpp"
#include "topology/medical/ViewerTrees.hpp"
#include "topology/medical/BasinPartition.hpp"
#include "topology/medical/TrilinearCache.hpp"
#include "topology/medical/MedicalTopologyCache.hpp"
#include "topology/topology/GraphLayout.hpp"
#include <imgui.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include "topology/medical/ReferenceCase.hpp"
#include "topology/medical/BranchNavigation.hpp"
#include <stdexcept>

namespace topology {
void MedicalView::request(bool rebuildTree, bool previewOnly) {
  if (pending_.valid())
    return;
  if (mode_ == 5) field_ = 0;
  error_.clear();
  loaded_ = false;
  comparisonDvr_ = 0;
  ++graphRevision_;
  selected_ = -1;
  analyzeAfterPreview_ = mode_ == 5 && !previewOnly;
  rebuildAfterPreview_ = rebuildTree;
  treePending_ = false;
  const auto directory = directory_;
  const auto source = source_;
  const MedicalSource files{directory_, caseNumber_, ctFile_, analysisField_};
  const int label = label_, field = field_, mode = mode_,
            intervals = intervals_;
  const float overlap = overlap_;
  const bool plTree = mode == 1 || mode == 2;
  const bool autoDetail = plTree && autoPlDetail_ && field != 1 && basinBackendAvailable();
  const double persistence = plTree && !autoPlDetail_ ? plPersistence_ : 0;
  const bool fullCT = fullCT_;
  const float roiMarginMm = roiMarginMm_;
  const bool includeRelatedLabels = includeRelatedLabels_, customBox = customBox_;
  const auto customBounds = customBounds_;
  buildState_ = std::make_shared<BuildState>();
  pending_ = std::async(std::launch::async, [=] {
    Result result;
    result.intervals = intervals; result.overlap = overlap;
    result.roiMode = fullCT ? "full" : customBox ? "custom" : "organ";
    result.source =
        source ? source
               : std::make_shared<MedicalVolume>(loadMedicalSource(files));
    if (!source && !result.source->analysisField.empty())
      std::cout << "Analysis field: " << result.source->analysisField << " (replaces raw HU)\n";
    result.roiLabel = label;
    if (!result.source->organs.empty() &&
        std::find(result.source->organs.begin(), result.source->organs.end(), label) == result.source->organs.end())
      result.roiLabel = result.source->organs.front();
    if (!fullCT && !customBox && result.source->organs.empty())
      throw std::runtime_error("An annotation is required for the requested organ box. Use the full CT or a manual box.");
    const auto start = std::chrono::steady_clock::now();
    const auto box = fullCT ? VolumeBox{glm::ivec3(0), result.source->dimensions}
                           : customBox ? customBounds
                           : organVolumeBox(*result.source, result.roiLabel, roiMarginMm, includeRelatedLabels);
    result.roiOffset = box.low;
    if (mode == 5) {
      result.analysisSource = result.source;
      if (!fullCT) {
        result.analysisSource = std::make_shared<MedicalVolume>(cropMedicalVolume(*result.source, box));
      }
      if (!result.analysisSource->analysisField.empty()) {
        // Only the exact trilinear GPU classifier needs integer HU (fractions stall it);
        // TTK trees keep the continuous field, where integer plateaus would be index-tied.
        auto quantized = std::make_shared<MedicalVolume>(*result.analysisSource);
        quantizeAnalysisField(*quantized, 1);
        result.analysisSource = std::move(quantized);
      }
      const auto &analysis = *result.analysisSource;
      result.preview = true;
      result.organ.dimensions = analysis.dimensions;
      result.organ.voxelToPatient = analysis.voxelToPatient;
      result.organ.offset = result.roiOffset;
      result.organ.density = analysis.density;
      result.organ.renderDensity = analysis.rawDensity; // Display the acquired HU; classify on the field.
      result.organ.mask.assign(analysis.density.size(), 1);
      result.organ.count = analysis.density.size();
      const auto range = std::minmax_element(result.organ.density.begin(), result.organ.density.end());
      result.organ.minimum = *range.first; result.organ.maximum = *range.second;
      return result; // Publish the CT before starting any topology work.
    }
    result.organ = cropRectangularVolume(*result.source, box, static_cast<ScalarField>(field));
    result.preview = previewOnly;
    if (result.preview) return result;
    try {
      const auto calculate = [&](double threshold) {
        result.persistence = threshold;
        return cachedMedicalTopology(result.organ, static_cast<ScalarField>(field),
            static_cast<MedicalTopologyMode>(mode), intervals, overlap,
            std::filesystem::path(directory) / ".cache" / "medical-v1", rebuildTree, threshold);
      };
      // Automatic detail removes only noise-level pairs (20 HU). It no longer escalates
      // to 80/320 HU: that buried most organs in the trunk (8 critical points left).
      auto cached = calculate(autoDetail ? automaticPrePruningHu(result.organ.count) : persistence);
      result.graph = std::move(cached.graph);
      result.treeCacheHit = cached.hit;
      result.treeCacheStatus = std::move(cached.status);
      std::cout << result.treeCacheStatus << '\n';
    } catch (const std::runtime_error &error) {
      result.error = error.what();
      result.preview = true;
      return result;
    }
    const auto positions = graphLayout2D(result.graph, mode == 2);
    if (result.persistence > 0) std::cout << "PL persistence threshold: " << result.persistence << '\n';
    for (unsigned i = 0; i < positions.size(); ++i)
      result.graph.nodes[i].position = positions[i];
    for (auto &edge : result.graph.edges)
      edge.path = {result.graph.nodes[edge.from].position,
                   result.graph.nodes[edge.to].position};
    std::cout << "CT " << (fullCT ? "full CT box" : "rectangular organ ROI") << " / "
              << scalarFieldUnit(static_cast<ScalarField>(field)) << " / mode " << mode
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

void MedicalView::requestTree(bool rebuildTree) {
  if (pending_.valid() || !analysisSource_) return;
  comparisonDvr_ = 0;
  ++graphRevision_;
  const auto source = source_, analysisSource = analysisSource_;
  const auto directory = directory_;
  const auto construction = static_cast<TrilinearBranchCriterion>(trilinearConstruction_);
  buildState_ = std::make_shared<BuildState>();
  const auto state = buildState_;
  error_.clear();
  computeMs_ = ImGui::GetCurrentContext() ? ImGui::GetTime() : 0;
  treePending_ = true;
  previewFrameReported_ = false;
  pending_ = std::async(std::launch::async, [=] {
    Result result;
    result.source = source;
    result.analysisSource = analysisSource;
    const auto &analysis = *analysisSource;
    TrilinearBuildOptions options;
    options.cancelled = [state] { return state->cancel.load(); };
    options.progress = [state](auto p) {
      state->completed = p.completed; state->total = p.total; state->stage = p.stage;
    };
    auto cached = cachedTrilinearProductionTree(analysis,
        std::filesystem::path(directory) / ".cache" / "trilinear-v1", options, rebuildTree);
    result.treeCacheHit = cached.hit;
    result.treeCacheStatus = std::move(cached.status);
    std::cout << result.treeCacheStatus << '\n';
    result.trilinear = std::make_shared<TrilinearContourTree>(std::move(cached.tree));
    result.exploration = std::make_shared<TrilinearExploration>(*result.trilinear, analysis,
        analysis.density.size(), options, construction);
    result.branches = std::shared_ptr<ContourBranches>(result.exploration, &result.exploration->hierarchy);
    result.graph = trilinearOrderingGraph(*result.trilinear);
    for (unsigned i = 0; i < result.graph.nodes.size(); ++i) {
      const auto &v = result.trilinear->nodes[i].value;
      result.graph.nodes[i].position.y = float(v.a.convert_to<long double>() +
          v.b.convert_to<long double>()*std::sqrt(v.d.convert_to<long double>()));
    }
    // Count native ownership once, off the UI thread. Each click can then
    // jump to a supported slice without scanning the entire CT.
    const auto bestSlices = [&](std::size_t n, auto owner) {
      std::vector<int> best(n, -1);
      std::vector<unsigned> peak(n), counts(n), touched;
      const auto plane = std::size_t(analysis.dimensions.x) * analysis.dimensions.y;
      for (int k = 0; k < analysis.dimensions.z; ++k) {
        for (auto i = plane * k; i < plane * (k + 1); ++i) {
          const auto id = owner(i);
          if (id >= n) continue;
          if (counts[id]++ == 0) touched.push_back(id);
        }
        for (auto id : touched) {
          if (counts[id] > peak[id]) { peak[id] = counts[id]; best[id] = k; }
          counts[id] = 0;
        }
        touched.clear();
      }
      return best;
    };
    result.criticalSlices = bestSlices(result.graph.nodes.size(), [&](std::size_t i) {
      const auto region = result.trilinear->vertexRegions[i];
      return region.kind == ContourRegion::Kind::Node ? region.index : unsigned(-1);
    });
    result.branchSlices = bestSlices(result.branches->branches.size(), [&](std::size_t i) {
      return result.exploration->nativeBranch[i];
    });
    const auto positions = graphLayout2D(result.graph);
    for (unsigned i = 0; i < positions.size(); ++i) result.graph.nodes[i].position = positions[i];
    for (auto &edge : result.graph.edges)
      edge.path = {positions[edge.from], positions[edge.to]};
    std::cout << "CT rectangular analysis / HU / mode 5: " << analysis.density.size()
              << " voxels, " << result.graph.nodes.size() << " nodes, "
              << result.graph.edges.size() << " edges\n";
    return result;
  });
}

void MedicalView::receiveResult() {
  if (!pending_.valid() ||
      pending_.wait_for(std::chrono::seconds(0)) != std::future_status::ready)
    return;
  try {
    auto result = pending_.get();
    treePending_ = false;
    source_ = std::move(result.source);
    clearPointFocus();
    if (!result.trilinear) {
      caseNumber_ = source_->caseNumber; caseInput_ = caseNumber_;
      label_ = result.roiLabel;
      computedIntervals_ = result.intervals; computedOverlap_ = result.overlap;
      computedRoiMode_ = result.roiMode;
    }
    studyBaselineActive_ = false; studyBaselineMask_.clear(); studyMetrics_.reset();
    studyBaselineSamples_ = 0;
    studyTrialStart_ = -1; studyEdits_ = 0;
    if (!result.trilinear) {
      organ_ = std::move(result.organ);
      volumeRenderer_.upload(organ_);
      std::vector<uint8_t> labels;
      if (!source_->labels.empty()) {
        labels.resize(organ_.density.size());
        for (unsigned i = 0; i < labels.size(); ++i) {
          const auto p = organ_.coordinates(i) + organ_.offset;
          labels[i] = source_->labels.at((std::size_t(p.z) * source_->dimensions.y + p.y) *
                                         source_->dimensions.x + p.x);
        }
      }
      volumeRenderer_.segmentationLabels(labels);
    }
    analysisSource_ = std::move(result.analysisSource);
    treeCacheHit_ = result.treeCacheHit;
    treeCacheStatus_ = std::move(result.treeCacheStatus);
    graph_ = std::move(result.graph);
    // trilinear_ is assigned below: decide by the result, not by the previous state.
    const bool ttkGraph = !result.trilinear && mode_ != 5;
    graphTrunk_ = ttkGraph ? graphTrunk(graph_) : std::vector<uint8_t>{};
    ttkModel_.reset();
    ttkRepresentative_.clear();
    if (ttkGraph && !graph_.nodes.empty()) {
      try {
        ttkModel_ = graphBranchModel(graph_, &organ_.scalar);
        ttkRepresentative_ = budgetRepresentatives(*ttkModel_->branches, ttkMeasure(), unsigned(visibleBudget_));
        std::cout << "Grouped TTK tree: " << ttkModel_->branches->branches.size() << " branches, "
                  << visibleBudget_ << " visible by subtree hypervolume\n";
      } catch (const std::exception &e) { // Not a tree (e.g. a cover graph): show it ungrouped.
        ttkModel_.reset();
        std::cout << "TTK graph shown without grouping: " << e.what() << '\n';
      }
    }
    computedPlPersistence_ = result.persistence;
    criticalSlices_ = std::move(result.criticalSlices);
    branchSlices_ = std::move(result.branchSlices);
    groupedGraph_ = false;
    graphSelectionAnchor_ = -1;
    nodeTransfers_.clear();
    renderSettings_.coloredOnly = false;
    plMaterials_.clear();
    coloredTrilinearBranches_.clear(); // Branch IDs of the previous tree are meaningless now.
    volumeRenderer_.discreteMaterials({}, {});
    volumeRenderer_.nodeTransfer(nullptr);
    segmentationGuide_.volume = false;
    inspectionPoints_ = {};
    inspectionTarget_ = -1;
    showPointInspection_ = false;
    sliceRegion_.reset();
    labelSlice_.reset();
    labelLinkStatus_.clear();
    sliceRegionDragging_ = false;
    regionOwners_.clear();
    regionMatches_.clear();
    openExploration_ = false;
    branches_ = std::move(result.branches);
    trilinear_ = std::move(result.trilinear);
    exploration_ = std::move(result.exploration);
    clearRegionSelection();
    continuous_.reset();
    measuresError_.clear();
    branchTransfer_.reset();
    selectedBranch_ = -1;
    editingTransferBranch_ = -1;
    graphView_ = {};
    graphComponents_ = graph_.componentCount();
    graphCycles_ = static_cast<int>(graph_.edges.size()) -
                   static_cast<int>(graph_.nodes.size()) + graphComponents_;
    if (branches_) {
      branchTransfer_ = std::make_unique<BranchTransfer>(*branches_);
      persistence_ = 0;
      // Budget of visible branches ranked by the construction measure (hypervolume by
      // default), not by persistence: persistence buries large organs in the trunk.
      if (initialSelection_ >= 0) branchTransfer_->representative = branches_->representatives(0);
      else branchTransfer_->representative = budgetRepresentatives(*exploration_,
          exploration_->constructionCriterion, unsigned(visibleBudget_));
      groupedGraph_ = false;
      for (unsigned b = 0; b < branchTransfer_->representative.size(); ++b)
        groupedGraph_ = groupedGraph_ || branchTransfer_->representative[b] != b;
      volumeRenderer_.topology(*trilinear_, *exploration_, *branchTransfer_);
      trilinearConstruction_ = static_cast<int>(exploration_->constructionCriterion);
      trilinearCriterion_ = static_cast<int>(exploration_->constructionCriterion); trilinearThreshold_ = 0;
      showBranches_ = false;
      topologyCenter_ =
          field_ == 0 ? center_ : (organ_.maximum + organ_.minimum) * 0.5f;
      topologyWidth_ = field_ == 0
                           ? width_
                           : std::max(1.f, organ_.maximum - organ_.minimum);
    }
    loaded_ = true;
    if (!trilinear_) slice_ = organ_.dimensions.z / 2;
    filterGraph();
    if (groupedGraph_) std::cout << "Grouped contour tree: " << visible_.nodes.size() << " of "
                                  << graph_.nodes.size() << " graph points shown\n";
    if (initialSelection_ >= 0 && !result.preview) {
      const auto node = std::find(visibleNodes_.begin(), visibleNodes_.end(), unsigned(initialSelection_));
      if (node == visibleNodes_.end())
        throw std::runtime_error("Selected node is outside the visible graph");
      select(static_cast<int>(node - visibleNodes_.begin()));
      initialSelection_ = -1;
      if (pendingExport_ && !pendingSuggestion_) exportSelectedSubtree(), pendingExport_ = false;
    }
    if (pendingSuggestion_ > 0 && trilinear_ && exploration_ && !result.preview) {
      const auto suggestions = suggestBranches(*exploration_, branchTransfer_->representative,
          TrilinearBranchCriterion::SampleSupportVolume, unsigned(pendingSuggestion_));
      if (suggestions.size() < unsigned(pendingSuggestion_))
        throw std::runtime_error("Fewer suggested branches than --select-suggestion");
      const auto branch = suggestions[pendingSuggestion_ - 1];
      selectBranch(int(branch));
      std::cout << "Suggested branch " << pendingSuggestion_ << ": " << branch << " ("
                << double(exploration_->measures[branch].subtreeVolumeMm3) << " mm^3 subtree)\n";
      if (pendingExport_) exportSelectedSubtree();
      if (pendingExport_ && subtreeExportStatus_.rfind("Saved ", 0) != 0) throw std::runtime_error(subtreeExportStatus_);
      pendingSuggestion_ = 0, pendingExport_ = false;
    }
    if (!result.preview) computeMs_ = (ImGui::GetTime() - computeMs_) * 1000;
    if (result.preview) {
      std::cout << "CT preview ready: " << organ_.count << " native samples; topology not required\n";
      if (analyzeAfterPreview_) requestTree(rebuildAfterPreview_);
    }
    if (trilinear_ && autoContinuousMeasures_) requestContinuousMeasures();
    if (!result.error.empty()) throw std::runtime_error(result.error);
  } catch (const std::exception &e) {
    error_ = e.what();
    treePending_ = false; // A failed/cancelled tree must not hide the CT preview.
    std::cerr << "CT analysis: " << error_ << (loaded_ ? "; CT preview retained\n" : "\n");
  }
}

void MedicalView::requestContinuousMeasures() {
  if (!trilinear_ || continuous_ || pendingMeasures_.valid()) return;
  const auto tree = trilinear_;
  const auto exploration = exploration_;
  const auto source = analysisSource_;
  measuresTree_ = tree;
  measuresError_.clear();
  pendingMeasures_ = std::async(std::launch::async, [tree, exploration, source] {
    return std::make_shared<TrilinearContinuousMeasures>(
        trilinearContinuousMeasures(*tree, *exploration, *source));
  });
}

void MedicalView::receiveContinuousMeasures() {
  if (!pendingMeasures_.valid() ||
      pendingMeasures_.wait_for(std::chrono::seconds(0)) != std::future_status::ready) return;
  try {
    auto measures = pendingMeasures_.get();
    // An old domain's optional work may finish after a new preview/tree is loaded.
    if (measuresTree_ == trilinear_) {
      continuous_ = std::move(measures);
      std::cout << "Continuous measures ready (optional branch bounds)\n";
    }
  } catch (const std::exception &e) {
    if (measuresTree_ == trilinear_) measuresError_ = e.what();
  }
  measuresTree_.reset();
}
} // namespace topology
