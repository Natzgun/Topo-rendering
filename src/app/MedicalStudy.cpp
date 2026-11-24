#include "topology/app/MedicalView.hpp"
#include <imgui.h>
#include <algorithm>
#include <cmath>

namespace topology {
void MedicalView::setStudySeed(glm::ivec3 cropSeed) {
  studySeed_ = cropSeed + organ_.offset;
  studySeedInput_ = *studySeed_;
}
void MedicalView::studySelectionChanged() {
  studyMetrics_.reset();
  if (studyTrialStart_ >= 0) ++studyEdits_;
}
void MedicalView::deactivateStudyBaseline() {
  if (!studyBaselineActive_) return;
  volumeRenderer_.select(organ_, nullptr);
  studyBaselineActive_ = false;
  studyBaselineMask_.clear();
  studyBaselineSamples_ = 0;
}
void MedicalView::applyStudyBaseline(bool connected) {
  if (field_ != 0) throw std::invalid_argument("Select the HU field before comparing HU methods");
  if (!studySeed_) throw std::invalid_argument("Mark/set a CT seed first for a comparable initial condition");
  const auto seed = *studySeed_ - organ_.offset;
  if (glm::any(glm::lessThan(seed, glm::ivec3(0))) || glm::any(glm::greaterThanEqual(seed, organ_.dimensions)))
    throw std::invalid_argument("Study seed is outside the current box");
  auto mask = selectHuInterval(organ_, studyHuLow_, studyHuHigh_,
      connected ? std::optional<glm::ivec3>(seed) : std::nullopt);
  clearPointFocus();
  std::vector<unsigned> members;
  for (unsigned i = 0; i < mask.size(); ++i) if (mask[i]) members.push_back(i);
  volumeRenderer_.selectBranch(-1);
  volumeRenderer_.topologyEnabled(false);
  volumeRenderer_.select(organ_, members.empty() ? nullptr : &members);
  studyBaselineMask_ = std::move(mask);
  studyBaselineSamples_ = members.size();
  studyBaselineActive_ = true; studyConnected_ = connected;
  appliedHuLow_ = studyHuLow_; appliedHuHigh_ = studyHuHigh_;
  appliedStudySeed_ = *studySeed_;
  selected_ = selectedBranch_ = graphSelectionAnchor_ = -1;
  playing_ = false;
  studySelectionChanged();
  updateRegionHighlights();
  studyStatus_ = members.empty() ? "Empty baseline selection (seed may be outside the HU interval). No focus is applied."
                                : "HU selection applied; annotations were not used by the selector.";
}

std::vector<uint8_t> MedicalView::studySelectionMask() const {
  if (studyBaselineActive_) return studyBaselineMask_;
  std::vector<uint8_t> mask(organ_.mask.size(), 0);
  if (pointFocus_) {
    for (auto member : pointFocus_->members) mask.at(member) = 1;
  } else if (branches_) {
    if (!regionSelectionActive_ && selectedBranch_ < 0)
      throw std::invalid_argument("Select contour regions or an individual branch first");
    for (unsigned i = 0; i < mask.size(); ++i) {
      const unsigned owner = exploration_->nativeBranch.at(i);
      mask[i] = regionSelectionActive_ ? regionSelection_.mask.at(owner) != 0
          : branchTransfer_->representative.at(owner) == unsigned(selectedBranch_);
    }
  } else if (regionSelectionActive_) {
    for (auto id : selectedRegionIds_)
      for (auto member : graph_.nodes.at(id).members) mask.at(member) = 1;
  } else if (selected_ >= 0) {
    for (auto member : visible_.nodes.at(selected_).members) mask.at(member) = 1;
  } else throw std::invalid_argument("Select regions or apply a HU comparator first");
  return mask;
}

void MedicalView::buildStudyReference() {
  if (!source_ || !studySeed_) throw std::invalid_argument("Load CT and mark a seed inside the reference lesion");
  auto reference = medicalLabelComponent(*source_, *studySeed_, unsigned(referenceLabel_));
  studyReference_ = std::move(reference);
  studyMetrics_.reset();
  studyStatus_ = "Full 3D six-connected annotation component set as evaluation reference. Selection unchanged.";
}
void MedicalView::captureStudyRow() {
  if (comparisonDvr_ != 0) throw std::invalid_argument("Restore the current graph DVR before capturing its selection.");
  if (!studyReference_ || !studySeed_) throw std::invalid_argument("Set a seed and build the 3D reference first");
  const auto mask = studySelectionMask();
  if (studyFingerprint_.empty()) studyFingerprint_ = medicalStudyFingerprint(*source_);
  const char *algorithms[]{"mapper", "ttk-merge", "ttk-split", "ttk-reeb"};
  StudyProtocol p;
  p.trial = studyTrialName_; p.notes = studyNotes_;
  p.seed = studyBaselineActive_ ? appliedStudySeed_ : *studySeed_;
  p.method = studyBaselineActive_ ? studyConnected_ ? "hu-connected-6" : "hu-interval" : "topology";
  p.algorithm = studyBaselineActive_ ? p.method :
      mode_ == 5 ? "contour-trilinear" : algorithms[mode_];
  p.interpolant = studyBaselineActive_ ? "native-samples-6-neighbor" :
      mode_ == 5 ? "native-trilinear" : mode_ == 0 ? "native-samples-6-neighbor" : "ttk-piecewise-linear";
  p.field = field_; p.roiMode = computedRoiMode_; p.labelAssistedRoi = computedRoiMode_ == "organ";
  p.guideVisible = segmentationGuide_.enabled && (segmentationGuide_.slice || segmentationGuide_.volume);
  p.usedReferenceForTuning = studyUsedReference_;
  if (studyBaselineActive_) { p.huLow = appliedHuLow_; p.huHigh = appliedHuHigh_; }
  if (pointFocus_) {
    p.seed = pointFocus_->seed + organ_.offset;
    if (pointFocus_->scope == PointScope::Local) {
      p.method = "hu-local-6";
      p.algorithm = p.method;
      p.interpolant = "native-samples-6-neighbor";
      p.huLow = pointFocus_->huLow; p.huHigh = pointFocus_->huHigh;
      p.radiusMm = pointFocus_->radiusMm;
    } else if (const auto point = inspectPoint(pointFocus_->seed)) {
      if (pointFocus_->scope == PointScope::Branch) {
        p.method = "original-branch";
        p.regionIds = {point->branch};
      } else {
        p.method = point->region.kind == ContourRegion::Kind::Arc ? "original-arc" : "critical-node";
        p.regionIds = {point->region.index};
      }
    }
  }
  p.intervals = computedIntervals_; p.overlap = computedOverlap_;
  p.detailCriterion = trilinear_ ? trilinearCriterion_ : 0;
  p.detailThreshold = trilinear_ ? trilinearThreshold_ : static_cast<float>(computedPlPersistence_);
  if (!studyBaselineActive_) {
    if (regionSelectionActive_) p.regionIds = selectedRegionIds_;
    else if (selectedBranch_ >= 0) p.regionIds = {unsigned(selectedBranch_)};
    else if (selected_ >= 0) p.regionIds = {visibleNodes_.at(selected_)};
  }
  if (studyTrialStart_ >= 0) {
    p.elapsedSeconds = ImGui::GetTime() - studyTrialStart_;
    p.selectionEdits = studyEdits_;
  }
  const bool topologicalDisplay = trilinear_ && topologyRendering_ && !studyBaselineActive_;
  p.windowCenter = topologicalDisplay ? topologyCenter_ : center_;
  p.windowWidth = topologicalDisplay ? topologyWidth_ : width_;
  p.opacity = opacity_; p.contextOpacity = renderSettings_.contextOpacity;
  p.yaw = camera_.yaw; p.pitch = camera_.pitch; p.distance = camera_.distance;
  p.stepVoxels = renderSettings_.stepVoxels;
  auto record = captureMedicalStudy(*source_, organ_, mask, *studyReference_, std::move(p),
                                    directory_, studyFingerprint_);
  studyMetrics_ = record.metrics;
  studyRecords_.push_back(std::move(record));
  studyTrialStart_ = -1;
  studyStatus_ = "Result captured in session. Export before closing the application.";
}

void MedicalView::loadStudyCase(int number) {
  if (pending_.valid()) throw std::invalid_argument("Wait for the current computation before switching cases");
  if (number < 0) throw std::invalid_argument("Case number must be nonnegative");
  caseNumber_ = number; caseInput_ = number; source_.reset(); customBox_ = false;
  ctFile_.clear(); analysisField_.clear(); // Fields belong to the loose CT they were computed on.
  studyReference_.reset(); studySeed_.reset(); studyFingerprint_.clear(); studyMetrics_.reset();
  studyBaselineActive_ = false; studyBaselineMask_.clear();
  studyTrialStart_ = -1; studyEdits_ = 0; label_ = 1;
  request(false, true);
}
void MedicalView::studyCaseEditor() {
  ImGui::SetNextWindowSizeConstraints({0, 0}, {480, ImGui::GetIO().DisplaySize.y - 32});
  if (!ImGui::BeginPopup("Medical cases")) return;
  const auto run = [&](auto action) {
    try { action(); } catch (const std::exception &e) { studyStatus_ = e.what(); }
  };
  ImGui::TextWrapped("Dataset: %s", directory_.c_str());
  ImGui::BeginDisabled(pending_.valid());
  if (caseList_.empty()) run([&] { caseList_ = availableMedicalCases(directory_); });
  if (ImGui::Button("Refresh cases")) run([&] { caseList_ = availableMedicalCases(directory_); });
  ImGui::BeginChild("Available cases", {0, 130}, true);
  for (int number : caseList_) {
    const auto label = "Case " + std::to_string(number);
    if (ImGui::Selectable(label.c_str(), number == caseNumber_)) {
      run([&] { loadStudyCase(number); });
      ImGui::CloseCurrentPopup();
    }
  }
  ImGui::EndChild();
  ImGui::InputInt("Case number", &caseInput_);
  if (ImGui::Button("Load / reload case")) run([&] {
    loadStudyCase(caseInput_); ImGui::CloseCurrentPopup();
  });
  ImGui::EndDisabled();
  if (!studyStatus_.empty()) ImGui::TextWrapped("%s", studyStatus_.c_str());
  ImGui::EndPopup();
}

void MedicalView::studyEditor() {
  if (!showStudy_) return;
  const auto display = ImGui::GetIO().DisplaySize;
  ImGui::SetNextWindowSize({600, 650}, ImGuiCond_FirstUseEver);
  ImGui::SetNextWindowSizeConstraints({300, 200}, {display.x - 24, display.y - 24});
  if (!ImGui::Begin("Selection validation", &showStudy_)) { ImGui::End(); return; }
  const auto extent = ImGui::GetWindowSize(), position = ImGui::GetWindowPos();
  ImGui::SetWindowPos({std::clamp(position.x, 12.f, std::max(12.f, display.x - extent.x - 12)),
                       std::clamp(position.y, 12.f, std::max(12.f, display.y - extent.y - 12))});
  const auto run = [&](auto action) {
    try { action(); } catch (const std::exception &e) { studyStatus_ = e.what(); }
  };
  ImGui::Text("Case %d | %zu captured rows", caseNumber_, studyRecords_.size());
  ImGui::TextWrapped("Optional pilot comparators and annotation metrics. "
      "These do not validate contour membership or independent local TFs.");
  ImGui::TextWrapped("Same CT box and seed for all methods. Labels are evaluation only; disclose any annotation-assisted localization or tuning.");
  ImGui::BeginDisabled(pending_.valid());
  ImGui::PushItemWidth(std::max(100.f, ImGui::GetContentRegionAvail().x * .5f));
  if (ImGui::CollapsingHeader("1. Seed and HU comparators", ImGuiTreeNodeFlags_DefaultOpen)) {
    ImGui::InputInt3("Seed (original CT)", &studySeedInput_.x);
    if (ImGui::Button("Set study seed")) run([&] {
      const auto p = studySeedInput_ - organ_.offset;
      if (glm::any(glm::lessThan(p, glm::ivec3(0))) || glm::any(glm::greaterThanEqual(p, organ_.dimensions)))
        throw std::invalid_argument("Seed must be inside the current analysis box");
      studySeed_ = studySeedInput_;
      studyStatus_ = "Seed set; reference and selection unchanged.";
    });
    ImGui::TextWrapped("Plain-click CT in Regions together to set this seed too. Close this window/popup first if it covers the CT.");
    ImGui::InputFloat("HU low", &studyHuLow_);
    ImGui::InputFloat("HU high", &studyHuHigh_);
    ImGui::TextDisabled("Inputs apply only when a comparator button is pressed.");
    ImGui::BeginDisabled(field_ != 0);
    if (ImGui::Button("Show HU interval")) run([&] { applyStudyBaseline(false); });
    ImGui::SameLine();
    if (ImGui::Button("Show HU + connected")) run([&] { applyStudyBaseline(true); });
    ImGui::EndDisabled();
    if (field_ != 0) ImGui::TextWrapped("Choose HU in Field to compare HU methods fairly.");
    ImGui::BeginDisabled(!regionSelectionActive_);
    if (ImGui::Button("Restore regional selection")) run([&] { applyRegionSelection(); });
    ImGui::EndDisabled();
    if (studyBaselineActive_)
      ImGui::Text("Applied: %s [%.3g, %.3g] HU", studyConnected_ ? "connected-6" : "global", appliedHuLow_, appliedHuHigh_);
    if (studyBaselineActive_ && studySeed_ && *studySeed_ != appliedStudySeed_)
      ImGui::TextWrapped("Seed changed after applying the comparator. Reapply it to use the new seed; captured parameters retain the applied seed.");
  }
  if (ImGui::CollapsingHeader("2. Reference and measurements", ImGuiTreeNodeFlags_DefaultOpen)) {
    ImGui::InputInt("Annotation label", &referenceLabel_);
    if (ImGui::Button("Build 3D reference from seed")) run([&] { buildStudyReference(); });
    ImGui::TextWrapped("Reference = one six-connected label component in the original CT, not the current slice. This button does not alter the selected region.");
    if (studyReference_) {
      ImGui::TextWrapped("Reference label %u | %zu samples | anchor %u",
          studyReference_->label, studyReference_->sourceIds.size(), studyReference_->sourceIds.front());
      if (ImGui::Button("Evaluate current selection")) run([&] {
        studyMetrics_ = evaluateMedicalSelection(*source_, organ_, studySelectionMask(), *studyReference_);
      });
    }
    if (studyMetrics_) {
      const auto &m = *studyMetrics_;
      ImGui::TextWrapped("Selected %zu | lesion %zu | intersection %zu | external %zu",
          m.selected, m.reference, m.intersection, m.outside());
      ImGui::Text("Coverage (full lesion) %.4f | Dice %.4f", m.coverage, m.dice);
      if (m.purity) ImGui::Text("Purity %.4f", *m.purity);
      else ImGui::TextUnformatted("Purity undefined (empty selection)");
      ImGui::TextWrapped("Lesion inside domain %.4f | within-domain coverage %.4f", m.domainFraction, m.coverageInDomain);
      ImGui::Text("External voxel-volume estimate %.6g mm^3", m.outside()*m.voxelMm3);
      if (m.referenceInDomain != m.reference)
        ImGui::TextWrapped("WARNING: this analysis domain clips the reference lesion. Full-lesion denominators are retained.");
    }
  }
  if (ImGui::CollapsingHeader("3. Capture and export", ImGuiTreeNodeFlags_DefaultOpen)) {
    ImGui::InputText("Trial name", studyTrialName_, sizeof(studyTrialName_));
    ImGui::Checkbox("I used annotations/metrics to tune selection", &studyUsedReference_);
    ImGui::InputText("Notes", studyNotes_, sizeof(studyNotes_));
    if (ImGui::Button("Start / restart trial")) {
      studyTrialStart_ = ImGui::GetTime(); studyEdits_ = 0;
      studyStatus_ = "Trial timer started. Capture ends it; only selection edits are counted.";
    }
    if (studyTrialStart_ >= 0)
      ImGui::Text("Elapsed %.1f s | selection edits %u", ImGui::GetTime() - studyTrialStart_, studyEdits_);
    else ImGui::TextWrapped("No active timer; elapsed time will be null unless a trial is started.");
    if (ImGui::Button("Capture current result")) run([&] { captureStudyRow(); });
    ImGui::InputText("Export directory", studyExportDirectory_, sizeof(studyExportDirectory_));
    ImGui::BeginDisabled(studyRecords_.empty());
    if (ImGui::Button("Export session CSV + JSON")) run([&] {
      const auto path = exportMedicalStudy(studyRecords_, studyExportDirectory_);
      studyStatus_ = "Exported: " + path.string();
    });
    ImGui::EndDisabled();
    ImGui::TextWrapped("Captured rows are immutable snapshots across cases. JSON includes the native selection as crop-index runs. Export explicitly before closing.");
    ImGui::BeginChild("Captured study rows", {0, 100}, true);
    for (std::size_t i = 0; i < studyRecords_.size(); ++i) {
      const auto &r = studyRecords_[i];
      ImGui::Text("%zu: case %d %s | coverage %.3f | external %zu", i + 1,
          r.caseNumber, r.protocol.method.c_str(), r.metrics.coverage, r.metrics.outside());
    }
    ImGui::EndChild();
  }
  ImGui::PopItemWidth();
  ImGui::EndDisabled();
  if (!studyStatus_.empty()) ImGui::TextWrapped("%s", studyStatus_.c_str());
  ImGui::TextWrapped("Sample-based correspondence, not exact continuous volume or diagnostic validation. Building a reference, hashing the source or exporting a large selection may take time.");
  ImGui::End();
}
} // namespace topology
