#include "topology/app/MedicalView.hpp"
#include "topology/medical/BranchNavigation.hpp"
#include <imgui.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <sstream>

namespace topology {
namespace {
double report(const TrilinearCriticalValue &value) {
  return double(value.a.convert_to<long double>() +
      value.b.convert_to<long double>()*std::sqrt(value.d.convert_to<long double>()));
}
} // namespace
std::optional<MedicalView::PointInspection> MedicalView::inspectPoint(glm::ivec3 crop) const {
  if (!trilinear_ || !exploration_ || !branchTransfer_) return std::nullopt;
  for (int axis = 0; axis < 3; ++axis)
    if (crop[axis] < 0 || crop[axis] >= organ_.dimensions[axis]) return std::nullopt;
  const auto id = organ_.index(crop);
  const auto region = trilinear_->vertexRegions.at(id);
  if (region.kind == ContourRegion::Kind::Outside) return std::nullopt;
  const auto branch = branches_->owner(region);
  return PointInspection{crop, crop + organ_.offset, organ_.density.at(id), region,
      branch, branchTransfer_->representative.at(branch), branchTransfer_->source(branch, *branches_)};
}

void MedicalView::captureInspectionPoint(glm::ivec3 crop) {
  if (inspectionTarget_ < 0 || inspectionTarget_ > 1 || !inspectPoint(crop)) return;
  inspectionPoints_[inspectionTarget_] = crop;
  inspectionTarget_ = inspectionTarget_ == 0 ? 1 : -1;
}

void MedicalView::pointInspectionEditor() {
  if (!showPointInspection_ || !trilinear_) {
    inspectionTarget_ = -1;
    return;
  }
  const auto display = ImGui::GetIO().DisplaySize;
  ImGui::SetNextWindowSize({460, 580}, ImGuiCond_FirstUseEver);
  ImGui::SetNextWindowSizeConstraints({std::min(320.f, display.x - 24), 200},
                                     {display.x - 24, display.y - 24});
  if (!ImGui::Begin("Compare CT points", &showPointInspection_)) {
    ImGui::End();
    if (!showPointInspection_) inspectionTarget_ = -1;
    return;
  }
  const auto size = ImGui::GetWindowSize(), pos = ImGui::GetWindowPos();
  ImGui::SetWindowPos({std::clamp(pos.x, 12.f, std::max(12.f, display.x - size.x - 12)),
                       std::clamp(pos.y, 12.f, std::max(12.f, display.y - size.y - 12))});
  ImGui::TextWrapped("Compare a point inside the suspected lesion with adjacent tissue. "
      "Uses native CT samples and original tree ownership, not guide labels.");
  if (ImGui::Button("Pick A then B")) inspectionTarget_ = 0;
  ImGui::SameLine();
  if (ImGui::Button("Clear points")) {
    inspectionPoints_ = {};
    inspectionTarget_ = -1;
  }
  if (inspectionTarget_ >= 0) {
    ImGui::TextWrapped("Click point %c on the CT slice. Scroll there to change slice. "
        "Escape cancels picking; normal CT selection is unchanged.", 'A' + inspectionTarget_);
    if (ImGui::Button("Stop picking")) inspectionTarget_ = -1;
  }
  std::array<std::optional<PointInspection>, 2> points;
  for (int i = 0; i < 2; ++i) {
    ImGui::PushID(i);
    ImGui::Separator();
    ImGui::Text("Point %c", 'A' + i);
    if (ImGui::SmallButton("Replace from CT")) inspectionTarget_ = i;
    if (inspectionPoints_[i]) points[i] = inspectPoint(*inspectionPoints_[i]);
    if (const auto &p = points[i]) {
      ImGui::TextWrapped("Original CT: (%d, %d, %d)", p->original.x, p->original.y, p->original.z);
      if (analysisSource_ && !analysisSource_->rawDensity.empty())
        // The tree uses the analysis field; the readout also shows the acquired HU.
        ImGui::TextWrapped("Crop: (%d, %d, %d) | field %.6g | original %.6g HU", p->crop.x, p->crop.y, p->crop.z,
            double(p->hu), double(analysisSource_->rawDensity.at(organ_.index(p->crop))));
      else
        ImGui::TextWrapped("Crop: (%d, %d, %d) | %.6g HU", p->crop.x, p->crop.y, p->crop.z, double(p->hu));
      ImGui::TextWrapped("Original %s: %u",
          p->region.kind == ContourRegion::Kind::Arc ? "arc" : "critical node/plateau", p->region.index);
      if (p->region.kind == ContourRegion::Kind::Arc) {
        const auto &arc = trilinear_->arcs.at(p->region.index);
        ImGui::TextWrapped("Arc endpoints: node %u (%.6g HU) to node %u (%.6g HU)",
            arc.from, report(trilinear_->nodes[arc.from].value),
            arc.to, report(trilinear_->nodes[arc.to].value));
      }
      ImGui::TextWrapped("Original branch: %u | displayed group: %u", p->branch, p->group);
      ImGui::TextWrapped("%zu original arcs in this branch", branches_->branches[p->branch].arcs.size());
      if (p->tfSource < 0) ImGui::TextUnformatted("Effective TF source: global");
      else ImGui::TextWrapped("Effective TF source: branch %d", p->tfSource);
      if (ImGui::SmallButton("Edit owning branch TF")) {
        editingTransferBranch_ = int(p->branch);
        showBranches_ = true;
      }
    } else ImGui::TextUnformatted("No point captured.");
    ImGui::PopID();
  }
  if (points[0] && points[1]) {
    const auto &a = *points[0], &b = *points[1];
    ImGui::Separator();
    ImGui::Text("HU difference: %.6g", double(std::abs(a.hu - b.hu)));
    if (a.region.kind == ContourRegion::Kind::Arc && b.region.kind == ContourRegion::Kind::Arc) {
      if (a.region.index == b.region.index)
        ImGui::TextWrapped("Same original arc. Arc-only editing would not separate these points. "
            "This does not prove anatomical inseparability.");
      else if (a.branch == b.branch)
        ImGui::TextWrapped("Different original arcs, same branch. Whole-branch selection combines existing tree detail.");
      else ImGui::TextWrapped("Different original arcs and branches.");
    } else ImGui::TextWrapped("At least one point belongs to a critical node/plateau, not an arc. "
        "No same-arc conclusion; inspect nearby samples too.");
    if (a.branch != b.branch && a.group == b.group)
      ImGui::TextWrapped("Display grouping combines these original branches.");
    if (a.tfSource == b.tfSource)
      ImGui::TextWrapped("Both points use the same TF source.");
    else ImGui::TextWrapped("These points use different TF sources.");
    if (ImGui::Button("Copy comparison")) {
      std::ostringstream report;
      report.precision(9);
      report << "Case " << caseNumber_ << "; crop offset " << organ_.offset.x << ' '
             << organ_.offset.y << ' ' << organ_.offset.z << "; box "
             << organ_.dimensions.x << ' ' << organ_.dimensions.y << ' ' << organ_.dimensions.z << '\n';
      for (unsigned i = 0; i < points.size(); ++i) {
        const auto &p = *points[i];
        report << char('A' + i) << ": original CT " << p.original.x << ' ' << p.original.y << ' '
               << p.original.z << "; HU " << p.hu << "; original "
               << (p.region.kind == ContourRegion::Kind::Arc ? "arc " : "node/plateau ")
               << p.region.index << "; branch " << p.branch << "; group " << p.group
               << "; TF source " << p.tfSource << " (-1=global)\n";
      }
      report << "Native samples; original ownership. No anatomical separation established.\n";
      ImGui::SetClipboardText(report.str().c_str());
    }
  }
  if (!topologyRendering_ || studyBaselineActive_)
    ImGui::TextWrapped("Local TF rendering is inactive; sources above describe the stored branch appearance.");
  ImGui::TextWrapped("Inspection only: no segmentation, scalar changes or per-arc TF is applied.");
  ImGui::End();
  if (!showPointInspection_) inspectionTarget_ = -1;
}

void MedicalView::trilinearBranchEditor() {
  if (!showBranches_) return;
  ImGui::SetNextWindowSize({530, 650}, ImGuiCond_FirstUseEver);
  const auto display = ImGui::GetIO().DisplaySize;
  ImGui::SetNextWindowSizeConstraints({std::min(340.f, display.x - 24), 200},
                                    {display.x - 24, display.y - 24});
  if (!ImGui::Begin("Trilinear branches / analysis box", &showBranches_)) { ImGui::End(); return; }
  const auto size = ImGui::GetWindowSize(), position = ImGui::GetWindowPos();
  ImGui::SetWindowPos({std::clamp(position.x, 12.f, std::max(12.f, display.x - size.x - 12)),
                       std::clamp(position.y, 12.f, std::max(12.f, display.y - size.y - 12))});
  bool transferChanged = false;
  if (!navigationMessage_.empty()) ImGui::TextColored({1.f, .78f, .35f, 1}, "%s", navigationMessage_.c_str());
  for (unsigned b = 0; b < branches_->branches.size(); ++b) {
    if (!isContextBranch(*branches_, b)) continue;
    ImGui::PushID(int(b));
    if (ImGui::SmallButton("Expand trunk")) expandSelected(b, 8); // Navigate into the trunk.
    ImGui::SameLine();
    if (ImGui::SmallButton("Select trunk explicitly")) {
      trunkSelectable_ = true;
      selectBranch(int(b));
      trunkSelectable_ = false;
    }
    ImGui::PopID();
  }
  ImGui::BeginDisabled(selectedBranch_ < 0);
  if (ImGui::SmallButton("Expand selected (5 children)") && selectedBranch_ >= 0) expandSelected(unsigned(selectedBranch_), 5);
  ImGui::EndDisabled();
  ImGui::SetNextItemWidth(220);
  if (ImGui::SliderInt("Visible branches", &visibleBudget_, 0, 1024, "%d", ImGuiSliderFlags_Logarithmic))
    applyRepresentatives(budgetRepresentatives(*exploration_,
        static_cast<TrilinearBranchCriterion>(std::min(trilinearCriterion_, 2)), unsigned(visibleBudget_)));
  ImGui::SameLine();
  ImGui::BeginDisabled(selectedBranch_ < 0);
  if (ImGui::SmallButton("Export selected subtree (NIfTI)")) exportSelectedSubtree();
  ImGui::EndDisabled();
  if (!subtreeExportStatus_.empty()) ImGui::TextWrapped("%s", subtreeExportStatus_.c_str());
  suggestionPanel();
  ImGui::TextWrapped("1. Choose a branch to edit its appearance");
  ImGui::TextWrapped("Use the branch list, right-click the volume, or use Edit seed branch TF in Selection. "
      "Local color/transparency edits do not change HU or cancel topology. "
      "Tree outlines mark selection or CT links, not TF colors.");
  if (editingTransferBranch_ >= 0)
    localTrilinearTransferEditor(unsigned(editingTransferBranch_));
  else
    ImGui::TextWrapped("No editing target yet. Choose a branch below, "
        "or use Local TF beside a linked CT candidate.");
  ImGui::Spacing();
  ImGui::TextUnformatted("2. Browse original branches");
  ImGui::Checkbox("List grouped originals", &listGroupedBranches_);
  std::vector<unsigned> visible;
  for (unsigned b = 0; b < branches_->branches.size(); ++b)
    if (listGroupedBranches_ || branchTransfer_->representative[b] == b) visible.push_back(b);
  ImGui::Text("%zu / %zu branches listed", visible.size(), branches_->branches.size());
  ImGui::BeginChild("Trilinear branch list", {0, 110}, true);
  ImGuiListClipper clipper;
  clipper.Begin(int(visible.size()));
  while (clipper.Step()) for (int row = clipper.DisplayStart; row < clipper.DisplayEnd; ++row) {
    const unsigned b = visible[row], group = branchTransfer_->representative[b];
    const int source = branchTransfer_->source(b, *branches_);
    const auto &tf = source < 0 ? transfer_ : *branchTransfer_->overrides[source];
    const auto &branch = branches_->branches[b];
    const auto preview = tf.sampleScalar(
        (report(trilinear_->nodes[branch.extremum].value) +
         report(trilinear_->nodes[branch.saddle].value))*.5, topologyCenter_, topologyWidth_);
    ImGui::PushID(int(b));
    if (ImGui::ColorButton("Edit branch appearance", ImVec4(preview.x, preview.y, preview.z, 1),
        ImGuiColorEditFlags_NoTooltip | ImGuiColorEditFlags_NoDragDrop,
        {ImGui::GetFrameHeight(), ImGui::GetFrameHeight()})) editingTransferBranch_ = int(b);
    ImGui::SameLine();
    char label[160];
    if (group != b)
      std::snprintf(label, sizeof(label), "Original %u | grouped under %u", b, group);
    else
      std::snprintf(label, sizeof(label), "Branch %u | %.6g HU persistence", b,
          double(exploration_->measures[b].persistenceHu));
    if (ImGui::Selectable(label, editingTransferBranch_ == int(b))) editingTransferBranch_ = int(b);
    if (ImGui::IsItemHovered() || ImGui::IsItemFocused())
      ImGui::SetTooltip("Original branch %u | displayed group %u\nRendered TF source: %d (-1 = global)\nLocal override: %s\nPreview at branch midpoint; not anatomical identity.",
          b, group, source, branchTransfer_->overrides[b] ? "saved" : "none");
    ImGui::PopID();
  }
  ImGui::EndChild();
  ImGui::Spacing();
  ImGui::TextWrapped("3. Group detail or rebuild the hierarchy");
  ImGui::TextWrapped("Display grouping preserves native HU and saved TF edits. "
      "Small branches remain available; support estimates are not continuous volume.");
  if (ImGui::CollapsingHeader("Group detail (keeps TFs)", ImGuiTreeNodeFlags_DefaultOpen)) {
  if (ImGui::Checkbox("Draw grouped branches", &groupedGraph_)) filterGraph();
  ImGui::Text("%zu / %zu graph points shown", visible_.nodes.size(), graph_.nodes.size());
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
  if (ImGui::Button("Show all branches")) { trilinearThreshold_ = 0; groupedGraph_ = false; changed = true; }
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
  ImGui::TextWrapped("Grouping changes the rendered representative, not the original "
      "regions. Show all branches restores saved local TFs.");
  }
  if (ImGui::CollapsingHeader("Build hierarchy (advanced)")) {
    ImGui::BeginDisabled(regionSelectionActive_ && !selectedRegionIds_.empty());
    ImGui::Checkbox("Native branch rendering", &topologyRendering_);
    ImGui::EndDisabled();
    if (regionSelectionActive_ && !selectedRegionIds_.empty())
      ImGui::TextWrapped("Joint branch selection requires topological rendering.");
    const char *construction[]{"Persistence (HU)", "Support volume (estimate)",
        "Support hypervolume (Riemann estimate)"};
    ImGui::TextWrapped("Built hierarchy: %s", construction[int(exploration_->constructionCriterion)]);
    ImGui::BeginDisabled(pending_.valid() || pendingMeasures_.valid());
    ImGui::TextUnformatted("Construction priority");
    ImGui::SetNextItemWidth(-1);
    ImGui::Combo("##Construction priority", &trilinearConstruction_, construction, 3);
    ImGui::TextWrapped("Rebuilding resets local TFs, TF undo, grouping and selection. "
        "It does not change HU or cancel the field.");
    if (ImGui::Button("Rebuild hierarchy..."))
      ImGui::OpenPopup("Confirm hierarchy rebuild");
    ImGui::EndDisabled();
    ImGui::SetNextWindowSize({std::min(420.f, display.x - 24), 0}, ImGuiCond_Appearing);
    if (ImGui::BeginPopupModal("Confirm hierarchy rebuild", nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
      ImGui::TextWrapped("Discard saved local TFs and their undo history, grouping "
          "and selection? Branch IDs can mean different regions after rebuilding. "
          "The original CT is preserved.");
      if (ImGui::Button("Keep current hierarchy")) ImGui::CloseCurrentPopup();
      if (ImGui::Button("Rebuild and discard local edits")) {
        requestTree(false);
        ImGui::CloseCurrentPopup();
      }
      ImGui::EndPopup();
    }
    if (!continuous_) {
      if (pendingMeasures_.valid())
        ImGui::TextUnformatted("Continuous bounds computing...");
      else if (ImGui::Button("Compute continuous bounds (optional)"))
        requestContinuousMeasures();
      if (!measuresError_.empty()) ImGui::TextWrapped("%s", measuresError_.c_str());
    }
    ImGui::TextWrapped("Field cancellation with tubes is not implemented yet. "
        "Rebuilding, grouping and transparency are not substitutes for it.");
  }
  if (selectedBranch_ >= 0 && ImGui::CollapsingHeader("Selected branch measures (diagnostics)")) {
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
    ImGui::Text("Editing: original branch %u", b);
    if (pointFocus_)
      ImGui::TextUnformatted("CT focus is unchanged by TF editing.");
    else if (regionSelectionActive_)
      ImGui::TextWrapped("Selection: union of %zu original branches (unchanged by TF editing).",
          selectedRegionIds_.size());
    else if (selectedBranch_ >= 0)
      ImGui::Text("Selection highlight: branch %d", selectedBranch_);
    else ImGui::TextUnformatted("Selection highlight: none");
    const int inherited = branchTransfer_->source(b, *branches_);
    if (inherited < 0) ImGui::TextUnformatted("Rendered TF: global");
    else ImGui::TextWrapped("Rendered TF: %s branch %d",
        inherited == int(b) ? "this" : "inherited from", inherited);
    const unsigned group = branchTransfer_->representative[b];
    if (group != b) {
      ImGui::TextWrapped("Displayed group: %u. This original branch is grouped; "
          "its saved local TF is NOT rendered until detail is restored.", group);
      if (ImGui::Button("Restore original detail")) {
        trilinearThreshold_ = 0;
        branchTransfer_->representative = branches_->representatives(0);
        filterGraph(); transferChanged = true;
      }
    } else ImGui::TextWrapped("Displayed group: this original branch");
    if (!topologyRendering_ || studyBaselineActive_)
      ImGui::TextWrapped("Branch TF rendering is inactive. The DVR is showing "
          "a global/comparator appearance, not these local TFs.");
    auto &tf = branchTransfer_->overrides[b];
    if (ImGui::CollapsingHeader("TF preview / tree HU axis"))
      localTrilinearTransferPreview(b);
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
    ImGui::Spacing();
    ImGui::BeginDisabled(branchTransfer_->history.empty());
    if (ImGui::Button("Undo last local TF edit")) {
      branchTransfer_->undo();
      transferChanged = true;
    }
    ImGui::EndDisabled();
    if (tf) {
      ImGui::TextWrapped("Quick appearance (all HU in this local TF)");
      if (ImGui::Button("Make transparent")) {
        branchTransfer_->remember(b);
        for (auto &point : tf->points) point.w = 0;
        transferChanged = true;
      }
      const auto &style = ImGui::GetStyle();
      if (ImGui::GetItemRectMax().x + style.ItemSpacing.x +
          ImGui::CalcTextSize("Make visible").x + 2*style.FramePadding.x <=
          ImGui::GetCursorScreenPos().x + ImGui::GetContentRegionAvail().x)
        ImGui::SameLine();
      if (ImGui::Button("Make visible")) {
        branchTransfer_->remember(b);
        for (auto &point : tf->points) point.w = .5f;
        transferChanged = true;
      }
      auto color = glm::vec3(tf->points[tf->points.size()/2]);
      const auto before = *tf;
      ImGui::TextWrapped("Uniform color (replaces all knot colors)");
      ImGui::SetNextItemWidth(-1);
      if (ImGui::ColorEdit3("##Uniform local color", &color.x)) {
        for (auto &point : tf->points) { point.x = color.x; point.y = color.y; point.z = color.z; }
        transferChanged = true;
      }
      if (ImGui::IsItemActivated()) {
        const auto current = *tf;
        *tf = before; branchTransfer_->remember(b); *tf = current;
      }
      ImGui::TextWrapped("Transparent means zero extinction, not a topology cancellation. "
          "Descendants without their own TF may inherit this appearance.");
    }
    const bool curveOpen = ImGui::CollapsingHeader("Edit HU curve");
    if (tf && curveOpen) {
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
    if (tf && curveOpen) for (unsigned i = 0; i < tf->points.size(); ++i) {
      ImGui::PushID(int(i));
      const auto domain = tf->scalarDomain(topologyCenter_, topologyWidth_);
      ImGui::Text("%.1f HU", domain.center + domain.width*(float(i)/(tf->points.size() - 1) - .5f));
      const auto before = *tf;
      transferChanged |= ImGui::ColorEdit3("Color", &tf->points[i].x);
      if (ImGui::IsItemActivated()) {
        const auto current = *tf;
        *tf = before; branchTransfer_->remember(b); *tf = current;
      }
      ImGui::SetNextItemWidth(-1);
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
void MedicalView::localTrilinearTransferPreview(unsigned b) {
  const auto bounds = graphView_.bounds(organ_.minimum, organ_.maximum);
  const int source = branchTransfer_->source(b, *branches_);
  const auto &rendered = source < 0 ? transfer_ : *branchTransfer_->overrides[source];
  const auto &saved = branchTransfer_->overrides[b];
  ImGui::TextWrapped("Vertical range follows tree pan/zoom in HU, not ordering ranks. "
      "Horizontal axis: extinction (1/mm). Color strips show RGB even when transparent.");
  ImGui::TextWrapped("Branch endpoints: %.9g .. %.9g HU",
      report(trilinear_->nodes[branches_->branches[b].saddle].value),
      report(trilinear_->nodes[branches_->branches[b].extremum].value));
  ImGui::TextWrapped("%s", saved ? "Rendered TF (left) | saved local TF (right)" : "Rendered TF (no local override)");
  const ImVec2 origin = ImGui::GetCursorScreenPos();
  const float width = ImGui::GetContentRegionAvail().x;
  const float labelWidth = std::min(width*.4f, ImGui::CalcTextSize("-12345.123 HU").x + 8);
  const float gap = 12, height = ImGui::GetTextLineHeight()*10;
  const float plotWidth = std::max(1.f, (width - labelWidth - gap)/2);
  const float top = origin.y + ImGui::GetTextLineHeight(), bottom = top + height;
  auto *draw = ImGui::GetWindowDrawList();
  const auto ink = ImGui::GetColorU32(ImGuiCol_Text);
  const auto grid = ImGui::GetColorU32(ImGuiCol_Border);
  const auto background = ImGui::GetColorU32(ImGuiCol_FrameBg);
  float maximum = .01f;
  for (const auto &point : rendered.points) maximum = std::max(maximum, point.w);
  if (saved) for (const auto &point : saved->points) maximum = std::max(maximum, point.w);
  for (unsigned column = 0; column < (saved ? 2u : 1u); ++column) {
    const auto &tf = column ? *saved : rendered;
    const float left = origin.x + labelWidth + column*(plotWidth + gap);
    draw->AddRectFilled({left, top}, {left + plotWidth, bottom}, background);
    for (unsigned row = 0; row <= 4; ++row) {
      const float y = top + height*row/4;
      draw->AddLine({left, y}, {left + plotWidth, y}, grid);
      if (!column) {
        char label[64];
        std::snprintf(label, sizeof(label), "%.7g", bounds.w + (bounds.z - bounds.w)*row/4);
        draw->AddText({origin.x, y - ImGui::GetTextLineHeight()*.5f}, ink, label);
      }
    }
    ImVec2 previous{};
    for (unsigned row = 0; row <= 80; ++row) {
      const float hu = bounds.w + (bounds.z - bounds.w)*row/80;
      const auto material = tf.sampleScalar(hu, topologyCenter_, topologyWidth_);
      const ImVec2 point(left + (plotWidth - 10)*std::clamp(material.w/maximum, 0.f, 1.f),
                         top + height*row/80);
      if (row) draw->AddLine(previous, point, ink, 2);
      if (row < 80)
        draw->AddRectFilled({left + plotWidth - 8, point.y},
            {left + plotWidth, point.y + height/80 + 1},
            ImGui::ColorConvertFloat4ToU32(ImVec4(material.x, material.y, material.z, 1)));
      previous = point;
    }
    char label[64];
    std::snprintf(label, sizeof(label), "0 .. %.3g", maximum);
    draw->AddText({left, bottom + 2}, ink, label);
  }
  ImGui::Dummy({width, height + 3*ImGui::GetTextLineHeight()});
  ImGui::TextWrapped("Tree HU range: %.9g .. %.9g. Preview only; "
      "expand Edit HU curve to change the knots.", double(bounds.z), double(bounds.w));
}
} // namespace topology
