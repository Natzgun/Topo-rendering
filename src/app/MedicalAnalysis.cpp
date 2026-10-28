#include "topology/app/MedicalView.hpp"
#include "topology/topology/GraphLayout.hpp"
#include <imgui.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace topology {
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
} // namespace topology
