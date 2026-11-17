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
  const char *construction[]{"Persistence (HU)", "Support volume (estimate)",
      "Support hypervolume (Riemann estimate)"};
  ImGui::Text("Built hierarchy: %s", construction[int(exploration_->constructionCriterion)]);
  ImGui::BeginDisabled(pending_.valid() || pendingMeasures_.valid());
  ImGui::Combo("Construction priority", &trilinearConstruction_, construction, 3);
  ImGui::TextWrapped("Rebuilding changes branch identities and resets local TFs, "
      "TF undo, grouping and selection. It does not change HU or cancel the field.");
  if (ImGui::Button("Rebuild hierarchy and reset local edits")) requestTree(false);
  ImGui::EndDisabled();
  ImGui::Separator();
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
    ImGui::Text("Construction pruning cost: %.6g", double(branch.pruningPriority));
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
    localTrilinearTransferEditor(b);
  }
  ImGui::Separator();
  if (transferChanged) volumeRenderer_.branchTransfer(*exploration_, *branchTransfer_);
  ImGui::TextWrapped("Local TFs use the original trilinear regions. "
      "Magenta marks uncertified GPU classification or an exceeded ray budget; it is not a branch. "
      "Right-click queries retry uncertain classification with the exact CPU reference.");
  ImGui::End();
}
void MedicalView::localTrilinearTransferEditor(unsigned b) {
    ImGui::PushID(int(b));
    bool transferChanged = false;
    ImGui::Text("Editing original branch %u", b);
    const int inherited = branchTransfer_->source(b, *branches_);
    ImGui::Text("TF source: %s", inherited < 0 ? "global" : inherited == int(b) ? "local" : "ancestor");
    if (inherited >= 0) ImGui::Text("Effective TF supplied by branch %d", inherited);
    if (branchTransfer_->representative[b] != b)
      ImGui::TextWrapped("Grouped under branch %u. Saved local edits resume when expanded.",
          branchTransfer_->representative[b]);
    auto &tf = branchTransfer_->overrides[b];
    if (!tf) {
      if (ImGui::Button("Create local TF")) {
        branchTransfer_->remember(b);
        tf = inherited < 0 ? transfer_ : *branchTransfer_->overrides[inherited];
        if (!tf->domain) tf->domain = TransferFunction::Domain{topologyCenter_, topologyWidth_};
        transferChanged = true;
      }
    } else if (ImGui::Button("Inherit TF")) {
      branchTransfer_->remember(b);
      tf.reset(); transferChanged = true;
    }
    ImGui::SameLine();
    ImGui::BeginDisabled(branchTransfer_->history.empty());
    if (ImGui::Button("Undo last local TF edit")) {
      branchTransfer_->undo();
      transferChanged = true;
    }
    ImGui::EndDisabled();
    if (tf) {
      auto domain = tf->scalarDomain(topologyCenter_, topologyWidth_);
      const bool levelChanged = ImGui::InputFloat("Local TF level (HU)", &domain.center);
      const bool widthChanged = ImGui::InputFloat("Local TF window (HU)", &domain.width);
      if (levelChanged || widthChanged) {
        if (std::isfinite(domain.center) && std::isfinite(domain.width) && domain.width >= 1) {
          branchTransfer_->remember(b);
          tf->domain = domain;
          transferChanged = true;
        }
      }
      ImGui::TextDisabled("Local axis only. Display window/level affects unpinned TFs.");
      if (ImGui::Button("Reset local TF")) {
        branchTransfer_->remember(b);
        tf = TransferFunction::softTissue();
        tf->domain = domain;
        transferChanged = true;
      }
    }
    if (tf) for (unsigned i = 0; i < tf->points.size(); ++i) {
      ImGui::PushID(int(i));
      const auto domain = tf->scalarDomain(topologyCenter_, topologyWidth_);
      ImGui::Text("%.1f HU", domain.center + domain.width*(float(i)/(tf->points.size() - 1) - .5f));
      const auto before = *tf;
      transferChanged |= ImGui::ColorEdit3("Color", &tf->points[i].x);
      if (ImGui::IsItemActivated()) {
        const auto current = *tf;
        *tf = before; branchTransfer_->remember(b); *tf = current;
      }
      ImGui::SameLine();
      ImGui::SetNextItemWidth(140);
      const auto beforeExtinction = *tf;
      transferChanged |= ImGui::SliderFloat("Extinction (1/mm)", &tf->points[i].w, 0, 1, "%.3f");
      if (ImGui::IsItemActivated()) {
        const auto current = *tf;
        *tf = beforeExtinction; branchTransfer_->remember(b); *tf = current;
      }
      ImGui::PopID();
    }
    if (transferChanged) volumeRenderer_.branchTransfer(*exploration_, *branchTransfer_);
    ImGui::PopID();
}
} // namespace topology
