#include "topology/app/MedicalView.hpp"
#include <imgui.h>
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace topology {
namespace {
double report(const TrilinearCriticalValue &value) {
  return double(value.a.convert_to<long double>() +
      value.b.convert_to<long double>()*std::sqrt(value.d.convert_to<long double>()));
}
} // namespace
void MedicalView::trilinearBranchEditor() {
  if (!showBranches_) return;
  ImGui::SetNextWindowSize({530, 650}, ImGuiCond_FirstUseEver);
  if (!ImGui::Begin("Trilinear branches / analysis box", &showBranches_)) { ImGui::End(); return; }
  bool transferChanged = false;
  ImGui::BeginDisabled(regionSelectionActive_ && !selectedRegionIds_.empty());
  ImGui::Checkbox("Native branch rendering", &topologyRendering_);
  ImGui::EndDisabled();
  if (regionSelectionActive_ && !selectedRegionIds_.empty())
    ImGui::TextDisabled("Joint branch selection requires topological rendering.");
  ImGui::TextWrapped("Display grouping preserves native HU and saved TF edits. "
      "Small branches remain available; support estimates are not continuous volume.");
  if (!continuous_) {
    if (pendingMeasures_.valid())
      ImGui::TextUnformatted("Optional continuous bounds computing; exploration remains available.");
    else if (ImGui::Button("Compute continuous bounds (optional)"))
      requestContinuousMeasures();
    if (!measuresError_.empty()) ImGui::TextWrapped("%s", measuresError_.c_str());
  }
  const char *criteria[]{"Persistence (HU)", "Native support (mm^3, estimate)",
      "Native hypervolume (HU*mm^3, estimate)", "Continuous volume upper bound (mm^3)",
      "Continuous hypervolume upper bound (HU*mm^3)"};
  bool changed = false;
  if (ImGui::BeginCombo("Detail criterion", criteria[trilinearCriterion_])) {
    for (int i = 0; i < 5; ++i) {
      ImGui::BeginDisabled(i >= 3 && !continuous_);
      if (ImGui::Selectable(criteria[i], trilinearCriterion_ == i)) {
        trilinearCriterion_ = i;
        changed = true;
      }
      ImGui::EndDisabled();
    }
    ImGui::EndCombo();
  }
  changed |= ImGui::InputFloat("Minimum detail", &trilinearThreshold_, 0, 0, "%.4g");
  if (ImGui::Button("Show all branches")) { trilinearThreshold_ = 0; changed = true; }
  if (changed) {
    if (!std::isfinite(trilinearThreshold_)) trilinearThreshold_ = 0;
    trilinearThreshold_ = std::max(0.f, trilinearThreshold_);
    if (trilinearCriterion_ < 3)
      branchTransfer_->representative = exploration_->representatives(
          static_cast<TrilinearBranchCriterion>(trilinearCriterion_), trilinearThreshold_);
    else branchTransfer_->representative = trilinearContinuousRepresentatives(*exploration_, *continuous_,
        trilinearCriterion_ == 3 ? TrilinearContinuousCriterion::Volume : TrilinearContinuousCriterion::Hypervolume,
        TrilinearRational(double(trilinearThreshold_)));
    filterGraph();
    transferChanged = true;
  }
  if (continuous_) {
    ImGui::Text("Unresolved continuous volume: %.6g mm^3", continuous_->unresolvedVolumeMm3.convert_to<double>());
    ImGui::TextWrapped("Continuous-bound criteria keep potentially significant unresolved branches. "
        "Bounds are conservative, not completed integration when unresolved volume is nonzero.");
  }
  std::vector<unsigned> visible;
  for (unsigned b = 0; b < branches_->branches.size(); ++b)
    if (branchTransfer_->representative[b] == b) visible.push_back(b);
  ImGui::Text("%zu / %zu branches", visible.size(), branches_->branches.size());
  ImGui::BeginChild("Trilinear branch list", {0, 150}, true);
  ImGuiListClipper clipper;
  clipper.Begin(int(visible.size()));
  while (clipper.Step()) for (int row = clipper.DisplayStart; row < clipper.DisplayEnd; ++row) {
    const unsigned b = visible[row];
    char label[120];
    std::snprintf(label, sizeof(label), "Branch %u | depth %u | %.4g HU", b,
        branches_->branches[b].depth, double(exploration_->measures[b].persistenceHu));
    if (ImGui::Selectable(label, selectedBranch_ == int(b))) selectBranch(b);
  }
  ImGui::EndChild();
  if (selectedBranch_ >= 0) {
    const unsigned b = selectedBranch_;
    const auto &branch = branches_->branches[b];
    const auto &m = exploration_->measures[b];
    ImGui::Separator();
    ImGui::Text("Branch %u | parent %d | persistence %.6g HU", b, branch.parent, double(m.persistenceHu));
    ImGui::Text("Native support: own %.6g / subtree %.6g mm^3 (estimate)",
        double(m.ownVolumeMm3), double(m.subtreeVolumeMm3));
    ImGui::Text("Native subtree hypervolume: %.6g HU*mm^3 (estimate)", double(m.subtreeHypervolumeHuMm3));
    if (continuous_) {
      const auto &continuous = continuous_->branches[b];
      ImGui::Text("Continuous subtree volume: [%.6g, %.6g] mm^3",
          continuous.subtreeVolume.lower.convert_to<double>(), continuous.subtreeVolume.upper.convert_to<double>());
      ImGui::Text("Continuous subtree hypervolume: [%.6g, %.6g] HU*mm^3",
          report(continuous.subtreeHypervolume.lower), report(continuous.subtreeHypervolume.upper));
    }
    ImGui::BeginDisabled(branch.parent < 0);
    if (ImGui::Button("Select parent")) selectBranch(branch.parent);
    ImGui::EndDisabled();
    const int inherited = branchTransfer_->source(b, *branches_);
    ImGui::Text("TF source: %s", inherited < 0 ? "global" : inherited == int(b) ? "local" : "ancestor");
    ImGui::InputFloat("Branch TF level (HU)", &topologyCenter_);
    ImGui::InputFloat("Branch TF window (HU)", &topologyWidth_);
    if (!std::isfinite(topologyCenter_)) topologyCenter_ = 40;
    if (!std::isfinite(topologyWidth_)) topologyWidth_ = 400;
    topologyWidth_ = std::max(1.f, topologyWidth_);
    auto &tf = branchTransfer_->overrides[b];
    if (!tf) {
      if (ImGui::Button("Create local TF")) {
        tf = inherited < 0 ? transfer_ : *branchTransfer_->overrides[inherited];
        transferChanged = true;
      }
    } else if (ImGui::Button("Inherit TF")) { tf.reset(); transferChanged = true; }
    if (tf) for (unsigned i = 0; i < tf->points.size(); ++i) {
      ImGui::PushID(int(i));
      ImGui::Text("%.1f HU", topologyCenter_ + topologyWidth_*(float(i)/(tf->points.size() - 1) - .5f));
      transferChanged |= ImGui::ColorEdit3("Color", &tf->points[i].x);
      ImGui::SameLine();
      ImGui::SetNextItemWidth(140);
      transferChanged |= ImGui::SliderFloat("Extinction (1/mm)", &tf->points[i].w, 0, 1, "%.3f");
      ImGui::PopID();
    }
  }
  ImGui::Separator();
  if (transferChanged) volumeRenderer_.branchTransfer(*exploration_, *branchTransfer_);
  ImGui::TextWrapped("Stage 5: native trilinear branch TFs and linked selection. "
      "Magenta marks uncertified GPU classification or an exceeded ray budget; it is not a branch. "
      "Right-click queries retry uncertain classification with the exact CPU reference.");
  ImGui::End();
}
} // namespace topology
