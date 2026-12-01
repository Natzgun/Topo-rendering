#include "topology/app/MedicalView.hpp"
#include "topology/app/BasinView.hpp"
#include "topology/topology/GraphLayout.hpp"
#include "topology/medical/MedicalModes.hpp"
#include "topology/medical/BranchNavigation.hpp"
#include <filesystem>
#include <imgui.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>

namespace topology {
namespace {
constexpr auto flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove |
                       ImGuiWindowFlags_NoSavedSettings;
void panel(const char *name, ImVec2 position, ImVec2 size) {
  ImGui::SetNextWindowPos(position);
  ImGui::SetNextWindowSize(size);
  ImGui::Begin(name, nullptr, flags);
}
} // namespace
MedicalView::MedicalView(std::string directory, int organ, int field, int mode,
                         int selected, bool fullCT, float roiMarginMm, bool includeRelatedLabels,
                         bool autoAnalyze, bool autoContinuousMeasures, int caseNumber,
                         std::string ctFile, std::string analysisField)
    : directory_(std::move(directory)), ctFile_(std::move(ctFile)), analysisField_(std::move(analysisField)),
      fullCT_(fullCT), roiMarginMm_(roiMarginMm),
      includeRelatedLabels_(includeRelatedLabels), autoContinuousMeasures_(autoContinuousMeasures),
      label_(organ), field_(field),
      mode_(mode), initialSelection_(selected) {
  if (!medicalModeSupported(mode))
    throw std::invalid_argument("Unsupported medical topology mode");
  caseNumber_ = caseNumber;
  caseInput_ = caseNumber >= 0 ? caseNumber : 8;
  camera_.distance = 5.0f;
  if (field_ != 1)
    anatomicalAppearance();
  autoPlDetail_ = selected < 0;
  if (!autoPlDetail_) plPersistence_ = 0;
  renderSettings_.contextOpacity = .10f;
  renderSettings_.nodeHighlight = true;
  renderSettings_.revealFocus = false;
  request(false, !(autoAnalyze || selected >= 0));
}
MedicalView::~MedicalView() {
  if (buildState_) buildState_->cancel = true;
}
MedicalView::Layout MedicalView::layout(glm::vec2 size) const {
  Layout l;
  const float leftWidth = (size.x - 36) * 0.52f;
  const float contentHeight = std::max(120.f, size.y - 174 - controlsHeight_ - 24);
  l.volumePos = {12, 174};
  l.volumeSize = {leftWidth, contentHeight * 0.59f};
  l.slicePos = {12, l.volumePos.y + l.volumeSize.y + 8};
  l.sliceSize = {leftWidth, contentHeight * 0.41f - 8};
  l.graphTitlePos = {leftWidth + 24, 174};
  l.graphPos = {leftWidth + 24 + 76, 212};
  l.graphSize = {std::max(1.f, size.x - l.graphPos.x - 12), contentHeight - 38};
  l.controlsPos = {12, size.y - controlsHeight_ - 12};
  l.controlsSize = {size.x - 24, controlsHeight_};
  return l;
}

void MedicalView::filterGraph() {
  const int previousNode = graphSelectionAnchor_;
  visible_ = {};
  visibleNodes_.clear();
  visibleBranches_.clear();
  if (groupedGraph_ && branches_ && branchTransfer_) {
    const int original = previousNode >= 0 ? int(branches_->nodeBranch.at(previousNode)) : selectedBranch_;
    visible_ = branches_->display(graph_, branchTransfer_->representative, visibleNodes_, visibleBranches_);
    const auto positions = graphLayout2D(visible_);
    for (unsigned i = 0; i < positions.size(); ++i) visible_.nodes[i].position = positions[i];
    for (auto &edge : visible_.edges)
      edge.path = {visible_.nodes[edge.from].position, visible_.nodes[edge.to].position};
    if (original >= 0) {
      selectedBranch_ = static_cast<int>(branchTransfer_->representative.at(original));
      const auto extremum = branches_->branches.at(selectedBranch_).extremum;
      const auto node = std::find(visibleNodes_.begin(), visibleNodes_.end(), extremum);
      selected_ = node == visibleNodes_.end() ? -1 : int(node - visibleNodes_.begin());
      if (!regionSelectionActive_) volumeRenderer_.selectBranch(selectedBranch_);
      updateNodeAppearance();
    }
    updateRegionHighlights();
    return;
  }
  if (ttkModel_ && !trilinear_) {
    // Same collapsed display as the grouped trilinear tree: only extrema and saddles
    // where a visible branch attaches; each drawn edge is a chain of superarcs.
    std::vector<unsigned> criticalIds;
    visible_ = ttkModel_->branches->display(ttkModel_->critical, ttkRepresentative_, criticalIds, visibleBranches_);
    const auto positions = graphLayout2D(visible_, mode_ == 2);
    for (unsigned i = 0; i < positions.size(); ++i) visible_.nodes[i].position = positions[i];
    for (auto &edge : visible_.edges)
      edge.path = {visible_.nodes[edge.from].position, visible_.nodes[edge.to].position};
    for (auto id : criticalIds) visibleNodes_.push_back(ttkModel_->ttkOfCritical.at(id));
    if (!regionSelectionActive_ && !studyBaselineActive_ && !pointFocus_) select(-1);
    updateRegionHighlights();
    return;
  }
  std::vector<int> map(graph_.nodes.size(), -1);
  for (unsigned i = 0; i < graph_.nodes.size(); ++i) {
    if (mode_ == 0 && graph_.nodes[i].members.size() < static_cast<unsigned>(minimumSize_))
      continue;
    map[i] = static_cast<int>(visible_.nodes.size());
    visible_.nodes.push_back(graph_.nodes[i]);
    visibleNodes_.push_back(i);
  }
  for (unsigned i = 0; i < graph_.edges.size(); ++i) {
    const auto &edge = graph_.edges[i];
    if (map[edge.from] >= 0 && map[edge.to] >= 0) {
      visible_.edges.push_back({static_cast<unsigned>(map[edge.from]),
                                static_cast<unsigned>(map[edge.to]),
                                edge.path});
    }
  }
  if (!regionSelectionActive_ && !studyBaselineActive_ && !pointFocus_) {
    const int oldSlice = slice_;
    select(trilinear_ && previousNode >= 0 && std::size_t(previousNode) < map.size() ? map[previousNode] : -1);
    if (trilinear_ && previousNode >= 0) slice_ = oldSlice;
  }
  updateRegionHighlights();
}
void MedicalView::linkSliceRegion() {
  regionOwners_.assign(branches_ ? branches_->branches.size() : graph_.nodes.size(), 0);
  if (!sliceRegion_) { updateRegionHighlights(); return; }
  if (branches_) {
    regionOwners_ = sliceRegionMatches(*sliceRegion_, branches_->branches.size(),
        [&](glm::ivec3 p) -> std::optional<unsigned> {
          if (labelSlice_ && !labelSlice_->contains(p)) return std::nullopt;
          const auto id = organ_.index(p);
          return exploration_->nativeBranch.at(id);
        });
  } else {
    for (unsigned n = 0; n < graph_.nodes.size(); ++n)
      for (auto id : graph_.nodes[n].members)
        if (labelSlice_ ? labelSlice_->contains(organ_.coordinates(id)) :
                         sliceRegion_->contains(organ_.coordinates(id))) {
          regionOwners_[n] = 1; break;
        }
  }
  updateRegionHighlights();
}
void MedicalView::linkGuidedSlice(glm::ivec2 seed) {
  if (!segmentationGuide_.enabled || !segmentationGuide_.slice || segmentationGuide_.opacity <= 0) {
    labelLinkStatus_ = "Enable Guides > Show dataset segmentations > CT slice first.";
    return;
  }
  if (!source_ || source_->labels.empty()) {
    labelLinkStatus_ = "This dataset has no segmentation labels.";
    return;
  }
  const auto labelAt = [&](glm::ivec3 p) {
    p += organ_.offset;
    return source_->labels.at((std::size_t(p.z)*source_->dimensions.y + p.y)*source_->dimensions.x + p.x);
  };
  const unsigned label = labelAt(glm::ivec3(seed, slice_));
  if (!label || label >= segmentationGuide_.visible.size() || !segmentationGuide_.visible[label]) {
    labelLinkStatus_ = "No visible dataset label at that point; previous link kept.";
    return;
  }
  labelSlice_ = sliceLabelComponent(glm::ivec2(organ_.dimensions), slice_, seed, labelAt);
  setStudySeed(glm::ivec3(seed, slice_));
  sliceRegion_ = labelSlice_->bounds;
  sliceRegionDragging_ = false;
  labelLinkStatus_.clear();
  linkSliceRegion();
  if (regionalWorkflow_) openExploration_ = true;
}
void MedicalView::updateRegionHighlights() {
  regionNodeHighlights_.assign(visible_.nodes.size(), 0);
  regionEdgeHighlights_.assign(visible_.edges.size(), 0);
  regionMatched_ = 0;
  regionMatches_.clear();
  if (regionOwners_.empty()) { updateSelectionHighlights(); return; }
  if (branches_) {
    std::vector<uint8_t> representatives(branches_->branches.size(), 0);
    for (unsigned b = 0; b < regionOwners_.size(); ++b)
      if (regionOwners_[b]) representatives.at(branchTransfer_->representative[b]) = 1;
    for (unsigned b = 0; b < representatives.size(); ++b)
      if (representatives[b]) regionMatches_.push_back(b);
    for (unsigned e = 0; e < visibleBranches_.size(); ++e)
      if (representatives[visibleBranches_[e]]) {
        regionEdgeHighlights_[e] = 1;
        regionNodeHighlights_[visible_.edges[e].from] = 1;
        regionNodeHighlights_[visible_.edges[e].to] = 1;
      }
    for (unsigned n = 0; n < visibleNodes_.size(); ++n)
      if (representatives[branchTransfer_->representative[branches_->nodeBranch[visibleNodes_[n]]]])
        regionNodeHighlights_[n] = 1;
  } else {
    for (unsigned n = 0; n < visibleNodes_.size(); ++n) {
      regionNodeHighlights_[n] = regionOwners_[visibleNodes_[n]];
      if (regionNodeHighlights_[n]) regionMatches_.push_back(visibleNodes_[n]);
    }
  }
  regionMatched_ = static_cast<unsigned>(regionMatches_.size());
  updateSelectionHighlights();
}
void MedicalView::linkSlicePoint(glm::ivec2 sample) {
  setStudySeed(glm::ivec3(sample, slice_));
  labelSlice_.reset();
  labelLinkStatus_.clear();
  sliceRegion_ = SliceRegion{glm::ivec3(sample, slice_), glm::ivec3(sample, slice_)};
  linkSliceRegion();
  // Overlapping Mapper cover elements (and terminal tree plateaus) need not
  // have a unique owner. Present every visible match instead of guessing one.
  if (!regionalWorkflow_) {
    select(-1);
    if (regionMatches_.size() == 1) selectExplorationElement(regionMatches_.front());
  }
  openExploration_ = true;
}
bool MedicalView::ttkTrunkNode(unsigned graphNode) const {
  if (ttkModel_) return ttkModel_->branches->branches.at(ttkModel_->branchOf.at(graphNode)).parent < 0;
  return graphNode < graphTrunk_.size() && graphTrunk_[graphNode];
}

void MedicalView::applyTtkRepresentatives(std::vector<unsigned> representative) {
  ttkRepresentative_ = std::move(representative);
  select(-1);
  filterGraph();
}

void MedicalView::select(int node) {
  selected_ = node;
  graphSelectionAnchor_ = selectedElement();
  selectedBranch_ = -1;
  volumeRenderer_.selectBranch(-1);
  const auto *members = node >= 0 && !trilinear_ ? &visible_.nodes.at(node).members : nullptr;
  if (members && ttkModel_) { // A click selects the whole grouped branch, as in the trilinear tree.
    const auto branch = ttkModel_->branchOf.at(visibleNodes_.at(node));
    selectionMembers_ = groupMembers(graph_, *ttkModel_, ttkRepresentative_, ttkRepresentative_.at(branch));
    members = &selectionMembers_;
  }
  // TTK graphs: the min..max path is the trunk; its superarc regions cover most of the volume.
  const bool graphTrunkNode = members && !trunkSelectable_ && !trunkOnClick_ && ttkTrunkNode(visibleNodes_.at(node));
  if (!trilinear_) {
    volumeRenderer_.select(organ_, graphTrunkNode ? nullptr : members);
    if (graphTrunkNode) {
      const auto [low, high] = graphTrunkRange(graph_, graphTrunk_);
      char text[256];
      std::snprintf(text, sizeof text, "Trunk (context): the min..max path of this tree spans %.4g to %.4g. "
                    "Its regions contain air, fat and soft tissue, so the volume is not selected.", low, high);
      navigationMessage_ = text;
      std::cout << "Trunk click: context only (" << low << " to " << high << ")\n";
    } else navigationMessage_.clear();
  }
  updateNodeAppearance();
  if (node < 0 || graphTrunkNode) return;

  if (trilinear_) {
    // The clicked critical node remains the selection. Its owning branch
    // supplies the spatial support for the continuous renderer.
    const auto id = visibleNodes_.at(node);
    selectedBranch_ = static_cast<int>(branches_->nodeBranch.at(id));
    if (groupedGraph_) selectedBranch_ = static_cast<int>(branchTransfer_->representative.at(selectedBranch_));
    if (isContextBranch(*branches_, unsigned(selectedBranch_)) && !trunkSelectable_ && !trunkOnClick_) {
      // The trunk spans air to bone: show where the node is, never select the whole volume.
      if (criticalSlices_.at(id) >= 0) slice_ = criticalSlices_.at(id);
      reportTrunkClick();
      return;
    }
    navigationMessage_.clear();
    volumeRenderer_.selectBranch(selectedBranch_);
    const int critical = criticalSlices_.at(id);
    const int support = critical >= 0 ? critical : branchSlices_.at(selectedBranch_);
    if (support >= 0) slice_ = support;
    return;
  }
  std::vector<unsigned> perSlice(organ_.dimensions.z, 0);
  const auto slab = unsigned(organ_.dimensions.x) * unsigned(organ_.dimensions.y);
  for (auto member : *members) ++perSlice[member / slab];
  const auto mostSamples = std::max_element(perSlice.begin(), perSlice.end());
  if (*mostSamples) slice_ = static_cast<int>(mostSamples - perSlice.begin());
}

void MedicalView::updateNodeAppearance() {
  const auto appearance = nodeTransfers_.find(selectedElement());
  volumeRenderer_.nodeTransfer(appearance == nodeTransfers_.end() ? nullptr : &appearance->second);
}

void MedicalView::openBasinReview(VolumeBox box, bool compareGraph) {
  if (!source_ || basinPending_.valid()) return;
  BasinViewOptions options;
  options.image = source_->ctFile;
  options.sequence = ResearchSequence::Ct;
  options.roi = box;
  basinError_.clear();
  if (compareGraph) {
    try {
      if (!studySeed_ || box.low != organ_.offset || box.high != organ_.offset + organ_.dimensions ||
          field_ == 1 || mode_ == 0 || (mode_ == 5 ? !exploration_ : graph_.nodes.empty()))
        throw std::invalid_argument("Compute an intensity or local contrast graph and mark its seed first.");
      const auto local = *studySeed_ - box.low;
      if (glm::any(glm::lessThan(local, glm::ivec3(0))) || glm::any(glm::greaterThanEqual(local, organ_.dimensions)))
        throw std::invalid_argument("The marked seed is outside the active graph box.");
      const auto seed = organ_.index(local);
      if (organ_.count != organ_.mask.size())
        throw std::invalid_argument("Comparison requires a rectangular analysis box with all samples present.");
      GraphSupportSnapshot snapshot{*studySeed_, {}, std::vector<uint8_t>(organ_.mask.size())};
      if (mode_ == 5) {
        if (!inspectPoint(local)) throw std::invalid_argument("No contour tree owner at the marked seed.");
        const auto owner = exploration_->nativeBranch.at(seed);
        snapshot.method = "Contour tree (exclusive branch " + std::to_string(owner) + ")";
        for (unsigned i = 0; i < snapshot.mask.size(); ++i) snapshot.mask[i] = exploration_->nativeBranch.at(i) == owner;
      } else {
        const GraphNode *owner = nullptr;
        for (const auto &node : graph_.nodes) {
          if (!std::binary_search(node.members.begin(), node.members.end(), seed)) continue;
          if (owner) throw std::runtime_error("More than one graph block owns the marked seed.");
          owner = &node;
        }
        if (!owner) throw std::invalid_argument("No graph block owns the marked seed.");
        const char *method = mode_ == 1 ? "Merge tree" : mode_ == 2 ? "Split tree" : "Contour tree (TTK, PL)";
        snapshot.method = std::string(method) + " (" + owner->label + ")";
        for (const auto i : owner->members) snapshot.mask.at(i) = 1;
      }
      options.graphSupport = std::move(snapshot);
    } catch (const std::exception &e) {
      basinError_ = e.what();
      return;
    }
  }
  basinPending_ = std::async(std::launch::async, [options = std::move(options)] {
    // No OpenGL objects are created until the first frame on the UI thread.
    return std::make_unique<BasinView>(options, false);
  });
  basinSource_ = source_->ctFile;
  comparisonRevision_ = graphRevision_;
  comparisonDvr_ = 0;
  basinReview_.reset();
}
void MedicalView::receiveBasinReview() {
  if (pending_.valid() || !basinPending_.valid() ||
      basinPending_.wait_for(std::chrono::seconds(0)) != std::future_status::ready) return;
  try {
    auto review = basinPending_.get();
    if (loaded_ && source_ && source_->ctFile == basinSource_) {
      basinReview_ = std::move(review);
      basinActive_ = true;
    }
  } catch (const std::exception &e) {
    if (source_ && source_->ctFile == basinSource_) basinError_ = e.what();
  }
}
void MedicalView::basinControls() {
  const bool hasReview = source_ && basinReview_ && source_->ctFile == basinSource_;
  ImGui::SameLine();
  ImGui::BeginDisabled(!loaded_ || !source_ || pending_.valid() || basinPending_.valid());
  if (ImGui::Button("Basin review...")) {
    auto center = organ_.offset + organ_.dimensions / 2;
    center.z = organ_.offset.z + slice_;
    if (pointFocus_) center = organ_.offset + pointFocus_->seed;
    const glm::ivec3 extent = glm::min(source_->dimensions, glm::ivec3{24, 24, 12});
    basinDraft_.low = glm::clamp(center - extent / 2, glm::ivec3(0), source_->dimensions - extent);
    basinDraft_.high = basinDraft_.low + extent;
    ImGui::OpenPopup("Basin analysis box");
  }
  ImGui::EndDisabled();
  if (basinPending_.valid()) { ImGui::SameLine(); ImGui::TextUnformatted("Opening CT for basin review..."); }
  if (source_ && source_->ctFile == basinSource_ && !basinError_.empty()) {
    ImGui::SameLine();
    if (ImGui::Button("Basin load error")) ImGui::OpenPopup("Basin error");
    if (ImGui::BeginPopup("Basin error")) { ImGui::TextWrapped("%s", basinError_.c_str()); ImGui::EndPopup(); }
  }
  if (ImGui::BeginPopup("Basin analysis box")) {
    if (hasReview && ImGui::Button("Resume basin review")) {
      basinActive_ = true;
      ImGui::CloseCurrentPopup();
    }
    const bool graphReady = field_ != 1 && mode_ != 0 && (mode_ == 5 ? bool(exploration_) : !graph_.nodes.empty());
    ImGui::TextWrapped("Compare the original graph support at a marked CT point with a basin in the same analysis box.");
    if (!graphReady || !studySeed_) ImGui::TextWrapped("Compute an intensity or local contrast graph and Ctrl+click an interior point in the CT slice first.");
    if (studySeed_) ImGui::Text("Marked point: (%d, %d, %d)", studySeed_->x, studySeed_->y, studySeed_->z);
    ImGui::BeginDisabled(!graphReady || !studySeed_ || pending_.valid() || basinPending_.valid());
    if (ImGui::Button("Compare graph with basins")) {
      openBasinReview({organ_.offset, organ_.offset + organ_.dimensions}, true);
      if (basinPending_.valid()) ImGui::CloseCurrentPopup();
    }
    ImGui::EndDisabled();
    if (!basinError_.empty()) ImGui::TextWrapped("%s", basinError_.c_str());
    ImGui::SeparatorText("Independent basin box");
    ImGui::TextUnformatted("Native CT indices (x, y, z). No segmentation is used.");
    ImGui::InputInt3("Lower bound", &basinDraft_.low.x);
    ImGui::InputInt3("Upper bound (exclusive)", &basinDraft_.high.x);
    bool valid = loaded_ && source_ && !pending_.valid() && !basinPending_.valid();
    for (int a = 0; valid && a < 3; ++a)
      valid = basinDraft_.low[a] >= 0 && basinDraft_.high[a] >= 2 &&
              basinDraft_.high[a] <= source_->dimensions[a] && basinDraft_.low[a] <= basinDraft_.high[a] - 2;
    if (!valid) ImGui::TextUnformatted("Each axis needs at least two samples inside the CT.");
    if (hasReview) ImGui::TextUnformatted("Opening another box replaces the current basin review.");
    ImGui::BeginDisabled(!valid);
    if (ImGui::Button("Open basin box")) {
      openBasinReview(basinDraft_);
      ImGui::CloseCurrentPopup();
    }
    ImGui::EndDisabled();
    ImGui::EndPopup();
  }
}
bool MedicalView::comparisonAvailable() const {
  return source_ && basinReview_ && source_->ctFile == basinSource_ &&
         comparisonRevision_ == graphRevision_ && basinReview_->comparisonReady();
}
void MedicalView::previewComparison(int choice) {
  comparisonDvr_ = comparisonAvailable() ? choice : 0;
}
bool MedicalView::frame(int fw, int fh) {
  const auto &io = ImGui::GetIO();
  capturesEscape_ = io.WantCaptureKeyboard ||
      ImGui::IsPopupOpen(nullptr, ImGuiPopupFlags_AnyPopupId | ImGuiPopupFlags_AnyPopupLevel);
  receiveContinuousMeasures();
  receiveResult();
  receiveBasinReview();
  if (seriesLoad_.valid() && seriesLoad_.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
    try { seriesView_ = seriesLoad_.get(); seriesActive_ = true; } catch (const std::exception &e) { error_ = e.what(); }
  }
  if (seriesActive_) { capturesEscape_ = true; if (seriesView_->frame(true)) seriesActive_ = false; return false; }
  if (basinActive_) {
    capturesEscape_ = true;
    if (basinReview_->frame(true)) basinActive_ = false;
    return false;
  }

  const auto size = io.DisplaySize;
  const bool busy = pending_.valid();
  panel("CT header", {12, 12}, {size.x - 24, 150});
  const bool back = ImGui::Button("Teaching surfaces");
  ImGui::SameLine();
  if (ImGui::Button("Load CT case...")) ImGui::OpenPopup("Medical cases");
  if (!ctFile_.empty()) {
    ImGui::SameLine();
    ImGui::Text("%s", std::filesystem::path(ctFile_).parent_path().filename().string().c_str());
  } else if (caseNumber_ >= 0) {
    ImGui::SameLine();
    ImGui::Text("Case %d", caseNumber_);
  }
  if (source_) {
    ImGui::SameLine();
    if (source_->analysisField.empty()) ImGui::TextDisabled("| field: raw HU");
    else ImGui::TextColored({1.f, .78f, .35f, 1}, "| topology on %s | display: original HU", source_->analysisField.c_str());
  }
  ImGui::SameLine();
  if (ImGui::Button("Open CT / MR series...")) ImGui::OpenPopup("Native NIfTI series");
  if (ImGui::BeginPopup("Native NIfTI series")) {
    namespace fs = std::filesystem;
    constexpr const char *collections[]{"BRaTS2021", "CT-ORG", "LiST", "MRA_IXI_HH"};
    const bool changed = ImGui::Combo("Dataset", &collection_, collections, 4);
    if (changed || ImGui::IsWindowAppearing() || ImGui::SmallButton("Refresh list")) {
      catalog_.clear(); seriesPath_[0] = '\0';
      auto root = fs::path(TOPOLOGY_CT_DIR).parent_path() / "dataset" / collections[collection_];
      if (collection_ != 0) root /= collection_ == 3 ? "imagesTr" : "volume";
      std::error_code ec;
      auto scan = [&](const fs::path &folder, bool subjects) {
        for (fs::directory_iterator it(folder,ec), end; !ec && it!=end; it.increment(ec)) {
          auto path=it->path(); auto name=path.filename().string();
          if (subjects) path /= name + "_flair.nii.gz";
          else if ((collection_ != 3 && name.rfind("volume-",0)!=0) ||
                   !(path.extension()==".nii" || (path.extension()==".gz" && path.stem().extension()==".nii"))) continue;
          std::error_code status;
          if (fs::is_regular_file(path,status)) catalog_.push_back(path);
        }
      };
      scan(root, collection_ == 0); std::sort(catalog_.begin(),catalog_.end());
    }
    if (catalog_.empty()) ImGui::TextUnformatted("No source images found in this collection.");
    if (ImGui::BeginCombo("Case / image", seriesPath_[0] ? fs::path(seriesPath_).filename().string().c_str() : "Choose a case")) {
      for (const auto &path : catalog_) if (ImGui::Selectable(path.filename().string().c_str())) {
        std::snprintf(seriesPath_,sizeof(seriesPath_),"%s",path.c_str());
        seriesType_ = collection_ == 0 ? 1 : collection_ == 3 ? 2 : 0;
        if (path.filename()=="BraTS2021_00495_flair.nii.gz") seriesBox_={{64,124,72},{124,202,116}};
        else if (collection_==3 && path.filename().string().rfind("IXI012",0)==0) { seriesBox_={{100,150,14},{132,182,24}}; calibrationBox_={{100,100,0},{215,285,100}}; }
        else seriesBox_={{0,0,0},{32,32,16}};
      }
      ImGui::EndCombo();
    }
    ImGui::InputText("Image (.nii / .nii.gz)", seriesPath_, sizeof(seriesPath_));
    ImGui::Combo("Sequence", &seriesType_, "CT (HU)\0FLAIR (zero background)\0TOF MRA\0");
    ImGui::InputInt3("Box start", &seriesBox_.low.x); ImGui::InputInt3("Box end (exclusive)", &seriesBox_.high.x);
    if (seriesType_ == 2) { ImGui::InputInt3("Calibration start", &calibrationBox_.low.x); ImGui::InputInt3("Calibration end", &calibrationBox_.high.x); }
    ImGui::BeginDisabled(seriesLoad_.valid() || !seriesPath_[0]);
    if (ImGui::Button("Open series")) {
      BasinViewOptions o; o.image = seriesPath_; o.roi = seriesBox_; o.sequence = static_cast<ResearchSequence>(seriesType_);
      o.zeroBackground = seriesType_ == 1; if (seriesType_ == 2) o.calibration = calibrationBox_;
      seriesLoad_ = std::async(std::launch::async,[o]{ return std::make_unique<BasinView>(o,false); }); ImGui::CloseCurrentPopup();
    }
    ImGui::EndDisabled(); ImGui::EndPopup();
  }
  if (seriesView_) { ImGui::SameLine(); if (ImGui::Button("Resume series")) seriesActive_ = true; }
  basinControls();
  studyCaseEditor();

  ImGui::BeginDisabled(busy);
  ImGui::SetNextItemWidth(245);
  if (ImGui::BeginCombo("Algorithm", medicalModeLabel(mode_))) {
    for (const auto &option : medicalModeOptions) {
      if (ImGui::Selectable(option.label, mode_ == option.mode) && mode_ != option.mode) {
        mode_ = option.mode;
        request(false, true);
      }
    }
    ImGui::EndCombo();
  }
  ImGui::SameLine();
  if (ImGui::Button("Compute graph")) {
    if (mode_ == 5 && loaded_ && analysisSource_) requestTree(false);
    else request(false, false);
  }
  ImGui::SameLine();
  ImGui::BeginDisabled(!source_);
  if (ImGui::Button("Analysis box...")) {
    // Initialise draft state from current mode.
    if (fullCT_)
      draftRoiMode_ = 1;
    else if (customBox_)
      draftRoiMode_ = 2;
    else
      draftRoiMode_ = 0;
    draftLabel_ = label_;
    draftBounds_ = loaded_ ? VolumeBox{organ_.offset, organ_.offset + organ_.dimensions}
                           : VolumeBox{{0, 0, 0}, source_->dimensions};
    ImGui::OpenPopup("Analysis domain");
  }
  if (ImGui::BeginPopup("Analysis domain")) {
    ImGui::TextUnformatted("ROI mode");
    ImGui::RadioButton("Organ / segmentation", &draftRoiMode_, 0);
    ImGui::SameLine();
    ImGui::RadioButton("Full CT", &draftRoiMode_, 1);
    ImGui::SameLine();
    ImGui::RadioButton("Manual box", &draftRoiMode_, 2);
    ImGui::Separator();

    bool valid = true;
    if (draftRoiMode_ == 0) {
      // ── Organ / segmentation ROI ─────────────────────────────────────────
      if (source_->organs.empty()) {
        ImGui::TextWrapped("No segmentation labels found in this case. "
                           "Load a case that includes a label file, or choose "
                           "Full CT / Manual box.");
        valid = false;
      } else {
        // Build a human-readable combo from the labels present in this CT.
        const auto &organs = source_->organs;
        ImGui::SetNextItemWidth(200);
        if (ImGui::BeginCombo("Segmentation label",
                              organName(*source_, draftLabel_))) {
          for (int i = 0; i < static_cast<int>(organs.size()); ++i) {
            const int lbl = organs[i];
            char entry[64];
            std::snprintf(entry, sizeof(entry), "%s (label %d)",
                          organName(*source_, lbl), lbl);
            if (ImGui::Selectable(entry, lbl == draftLabel_))
              draftLabel_ = lbl;
          }
          ImGui::EndCombo();
        }
        ImGui::SliderFloat("Margin (mm)", &roiMarginMm_, 0.f, 60.f, "%.0f mm");
        ImGui::Checkbox("Include related labels (liver + tumour)",
                        &includeRelatedLabels_);
        ImGui::TextWrapped("The ROI box will be derived automatically from the "
                           "voxels annotated as \"%s\".",
                           organName(*source_, draftLabel_));
      }
    } else if (draftRoiMode_ == 1) {
      // ── Full CT ──────────────────────────────────────────────────────────
      ImGui::TextWrapped("The entire CT volume will be used as the analysis domain.");
    } else {
      // ── Manual box ───────────────────────────────────────────────────────
      ImGui::InputInt3("First voxel (x, y, z)", &draftBounds_.low.x);
      ImGui::InputInt3("End, exclusive (x, y, z)", &draftBounds_.high.x);
      for (int axis = 0; axis < 3; ++axis)
        valid &= draftBounds_.low[axis] >= 0 &&
                 draftBounds_.high[axis] <= source_->dimensions[axis] &&
                 draftBounds_.low[axis] <= draftBounds_.high[axis] - 2LL;
      ImGui::Text("CT size: %d x %d x %d", source_->dimensions.x,
                  source_->dimensions.y, source_->dimensions.z);
      ImGui::TextUnformatted("Use at least two voxels per axis.");
    }

    ImGui::Separator();
    ImGui::BeginDisabled(!valid);
    if (ImGui::Button("Apply")) {
      fullCT_    = (draftRoiMode_ == 1);
      customBox_ = (draftRoiMode_ == 2);
      if (draftRoiMode_ == 0) label_ = draftLabel_;
      if (draftRoiMode_ == 2) customBounds_ = draftBounds_;
      request(false, false);
      ImGui::CloseCurrentPopup();
    }
    ImGui::EndDisabled();
    ImGui::SameLine();
    if (ImGui::Button("Cancel")) ImGui::CloseCurrentPopup();
    ImGui::EndPopup();
  }
  ImGui::EndDisabled();
  if ((mode_ >= 1 && mode_ <= 3) || branches_) {
    ImGui::SameLine();
    if (ImGui::Button("Graph detail...")) ImGui::OpenPopup("Graph detail settings");
    if (ImGui::BeginPopup("Graph detail settings")) {
      if (mode_ >= 1 && mode_ <= 3) {
        const char *fields[] = {"Original HU", "Superior height (mm)", "Local contrast (5 mm)"};
        if (ImGui::Combo("Analysis field", &field_, fields, 3)) {
          plPersistence_ = 0;
          request(false, false);
          ImGui::CloseCurrentPopup();
        }
      }
      if (mode_ == 1 || mode_ == 2) {
        ImGui::BeginDisabled(!basinBackendAvailable());
        ImGui::SetNextItemWidth(115);
        if (ImGui::InputFloat(field_ == 1 ? "Persistence (mm)" : "Persistence (HU)", &plPersistence_))
          plPersistence_ = std::isfinite(plPersistence_) ? std::max(0.f, plPersistence_) : 0.f;
        if (ImGui::Button("Apply and compute")) { autoPlDetail_ = false; request(false, false); ImGui::CloseCurrentPopup(); }
        ImGui::SameLine();
        if (ImGui::Button("Compute original")) { autoPlDetail_ = false; plPersistence_ = 0; request(false, false); ImGui::CloseCurrentPopup(); }
        if (ImGui::Button("Automatic detail")) { autoPlDetail_ = true; request(false, false); ImGui::CloseCurrentPopup(); }
        ImGui::TextWrapped("Automatic detail tries a bounded set of thresholds; it can merge small features.");
        ImGui::EndDisabled();
        if (!basinBackendAvailable()) ImGui::TextUnformatted("TTK simplification unavailable in this build.");
        ImGui::TextWrapped("0 bypasses simplification. Recomputing changes graph IDs and clears local materials; the CT signal is unchanged.");
      } else if (branches_) {
        if (ImGui::Checkbox("Draw grouped branches", &groupedGraph_)) filterGraph();
        ImGui::Text("%zu / %zu graph points shown", visible_.nodes.size(), graph_.nodes.size());
        if (ImGui::Button("Adjust branch detail...")) { showBranches_ = true; ImGui::CloseCurrentPopup(); }
      }
      ImGui::EndPopup();
    }
  }
  ImGui::EndDisabled();

  if (busy) {
    ImGui::TextUnformatted(treePending_ || mode_ != 5 ? "Computing graph..." : "Loading CT...");
    if (treePending_ && buildState_) {
      const auto complete = buildState_->completed.load(), total = buildState_->total.load();
      if (total) {
        ImGui::SameLine();
        ImGui::Text("%zu / %zu", complete, total);
      }
      ImGui::SameLine();
      if (ImGui::SmallButton("Cancel")) buildState_->cancel = true;
    }
  } else if (!error_.empty()) {
    ImGui::TextWrapped("%s", error_.c_str());
    if (mode_ == 5 && fullCT_ && loaded_)
      ImGui::TextUnformatted("Use Analysis box to compute the trilinear tree on a smaller region.");
  } else if (loaded_) {
    ImGui::Text("%d x %d x %d voxels | %s", organ_.dimensions.x, organ_.dimensions.y,
        organ_.dimensions.z, graph_.nodes.empty() ? "CT ready" :
        treeCacheHit_ ? "Graph loaded from cache" : "Graph computed");
    if ((mode_ == 1 || mode_ == 2) && !graph_.nodes.empty()) {
      const auto arcs = std::count_if(graph_.nodes.begin(), graph_.nodes.end(), [](const auto &node) {
        return node.interval == GraphNode::superarcRegionInterval;
      });
      ImGui::Text("%zu critical | %zu superarcs | %zu drawn | tau %.3g %s", graph_.nodes.size() - arcs,
                  std::size_t(arcs), visible_.nodes.size(), computedPlPersistence_, scalarFieldUnit(static_cast<ScalarField>(field_)));
    }
    if (comparisonAvailable()) {
      int choice = comparisonDvr_;
      ImGui::SetNextItemWidth(195);
      if (ImGui::Combo("DVR support", &choice, "Current graph view\0Graph seed proposal\0Basin seed proposal\0")) previewComparison(choice);
      if (const auto k = basinReview_->disagreementSlice()) {
        ImGui::SameLine();
        if (ImGui::SmallButton("Go to disagreement slice")) slice_ = *k - organ_.offset.z;
      }
    }
  }
  ImGui::End();
  if (!loaded_) return back;

  const auto screen = layout({size.x, size.y});
  const auto im = [](glm::vec2 v) { return ImVec2(v.x, v.y); };
  const ImVec2 volumePos = im(screen.volumePos), volumeSize = im(screen.volumeSize);
  const ImVec2 slicePos = im(screen.slicePos), sliceSize = im(screen.sliceSize);
  const ImVec2 graphTitlePos = im(screen.graphTitlePos);
  const ImVec2 graphPos = im(screen.graphPos), graphSize = im(screen.graphSize);
  const bool hasGraph = !visible_.nodes.empty();
  const auto inside = [&](ImVec2 pos, ImVec2 extent) {
    return io.MousePos.x >= pos.x && io.MousePos.x < pos.x + extent.x &&
           io.MousePos.y >= pos.y && io.MousePos.y < pos.y + extent.y;
  };
  const auto viewport = [&](ImVec2 p, ImVec2 extent) {
    const float sx = fw / size.x, sy = fh / size.y;
    return Viewport{int(p.x * sx), int((size.y - p.y - extent.y) * sy),
                    std::max(1, int(extent.x * sx)), std::max(1, int(extent.y * sy))};
  };
  const auto graphExtent = glm::vec2(graphSize.x, graphSize.y);
  if (!io.WantCaptureMouse) {
    if (inside(volumePos, volumeSize)) {
      if (ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
        camera_.yaw -= io.MouseDelta.x * 0.008f;
        camera_.pitch = std::clamp(camera_.pitch + io.MouseDelta.y * 0.008f, -1.4f, 1.4f);
      }
      camera_.distance = std::clamp(camera_.distance - io.MouseWheel * 0.35f, 3.8f, 12.f);
    }
    if (inside(slicePos, sliceSize)) {
      slice_ = std::clamp(slice_ + static_cast<int>(io.MouseWheel), 0, organ_.dimensions.z - 1);
      if (io.KeyCtrl && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
        const float nativeAspect = glm::length(glm::vec3(organ_.voxelToPatient[0])) * organ_.dimensions.x /
                                   (glm::length(glm::vec3(organ_.voxelToPatient[1])) * organ_.dimensions.y);
        const auto vp = viewport(slicePos, sliceSize);
        if (vp.width > 0 && vp.height > 0) {
          const glm::vec2 uv{(io.MousePos.x - slicePos.x) / sliceSize.x, 1.f - (io.MousePos.y - slicePos.y) / sliceSize.y};
          if (const auto sample = sliceNativeSample(uv, glm::ivec2(organ_.dimensions), float(vp.width) / vp.height / nativeAspect))
            setStudySeed(glm::ivec3(*sample, slice_));
        }
      }
    }
    if (hasGraph && inside(graphPos, graphSize)) {
      if (ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
        graphDragging_ = true;
        graphMoved_ = false;
      }
      if (io.MouseWheel != 0)
        graphView_.zoomAt(std::exp(io.MouseWheel * .2f),
            {io.MousePos.x - graphPos.x, io.MousePos.y - graphPos.y}, graphExtent);
    }
    if (graphDragging_ && ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
      graphMoved_ = true;
      graphView_.pan({io.MouseDelta.x, io.MouseDelta.y}, graphExtent);
    }
    if (graphDragging_ && !graphMoved_ && inside(graphPos, graphSize) &&
        ImGui::IsMouseReleased(ImGuiMouseButton_Left)) {
      const auto p = graphView_.position({io.MousePos.x - graphPos.x, io.MousePos.y - graphPos.y},
          graphExtent, organ_.minimum, organ_.maximum);
      const auto bounds = graphView_.bounds(organ_.minimum, organ_.maximum);
      const glm::vec2 units((bounds.y - bounds.x) / graphSize.x, (bounds.w - bounds.z) / graphSize.y);
      int closest = -1;
      float distance = 12.f;
      for (unsigned i = 0; i < visible_.nodes.size(); ++i) {
        const float candidate = glm::length((visible_.nodes[i].position - p) / units);
        if (candidate < distance) {
          distance = candidate;
          closest = static_cast<int>(i);
        }
      }
      // PL edges connect a critical point to the marker for its superarc.
      // Clicking the line is easier than finding that marker in a dense tree.
      if (closest < 0 && mode_ >= 1 && mode_ <= 3) {
        distance = 7.f;
        for (const auto &edge : visible_.edges) {
          const auto a = (visible_.nodes[edge.from].position - p) / units;
          const auto b = (visible_.nodes[edge.to].position - p) / units;
          const auto ab = b - a;
          const auto t = std::clamp(-glm::dot(a, ab) / std::max(1e-6f, glm::dot(ab, ab)), 0.f, 1.f);
          const float candidate = glm::length(a + t * ab);
          if (candidate < distance) {
            distance = candidate;
            closest = int(visible_.nodes[edge.from].interval == GraphNode::superarcRegionInterval ? edge.from : edge.to);
          }
        }
      }
      if (closest != selected_) select(closest);
      comparisonDvr_ = 0;
      volumeInteractionUntil_ = ImGui::GetTime() + .15;
    }
  }
  if (!ImGui::IsMouseDown(ImGuiMouseButton_Left)) graphDragging_ = false;

  panel("CT controls", im(screen.controlsPos), im(screen.controlsSize));
  ImGui::BeginDisabled(busy);
  displayControls();
  ImGui::EndDisabled();
  // Fit the panel to its controls next frame (no scrolling), within 40 % of the window.
  const float needed = ImGui::GetCursorPosY() + ImGui::GetStyle().WindowPadding.y - ImGui::GetStyle().ItemSpacing.y;
  controlsHeight_ = std::clamp(needed, 134.f, std::max(134.f, size.y * .4f));
  ImGui::End();
  branchEditor();

  volumeRenderer_.topologyEnabled(bool(trilinear_));
  volumeRenderer_.segmentationGuide(segmentationGuide_);
  if (!io.WantCaptureMouse && (inside(volumePos, volumeSize) || inside(graphPos, graphSize)) &&
      (ImGui::IsMouseDragging(ImGuiMouseButton_Left) || io.MouseWheel != 0))
    volumeInteractionUntil_ = ImGui::GetTime() + .15;
  const auto settings = ImGui::GetTime() < volumeInteractionUntil_
                      ? renderSettings_.forInteraction() : renderSettings_;
  const bool preview = comparisonDvr_ != 0 && comparisonAvailable();
  if (preview)
    basinReview_->drawComparisonDvr(viewport(volumePos, volumeSize), camera_, transfer_,
                                    center_, width_, opacity_, comparisonDvr_ == 2, settings);
  else {
    auto dvrSettings = settings;
    dvrSettings.focusAtMaskEntry = mode_ >= 1 && mode_ <= 3;
    if (plMaterials_.count(selectedElement())) dvrSettings.nodeHighlight = false;
    volumeRenderer_.draw(viewport(volumePos, volumeSize), camera_, center_, width_, opacity_,
                         0, 0, false, -1, false, dvrSettings);
  }
  const auto sliceViewport = viewport(slicePos, sliceSize);
  auto sliceSettings = settings;
  sliceSettings.referenceSlice = preview;
  sliceSettings.sliceAnalysisField = sliceShowsAnalysisField();
  volumeRenderer_.draw(sliceViewport, camera_, center_, width_, opacity_, 0, 0, false, slice_, false, sliceSettings);
  if (preview) {
    const float nativeAspect = glm::length(glm::vec3(organ_.voxelToPatient[0])) * organ_.dimensions.x /
                               (glm::length(glm::vec3(organ_.voxelToPatient[1])) * organ_.dimensions.y);
    basinReview_->drawComparisonContours(slice_, {slicePos.x, slicePos.y}, {sliceSize.x, sliceSize.y},
                                         float(sliceViewport.width) / sliceViewport.height / nativeAspect);
  }
  if (treePending_ && !previewFrameReported_) {
    std::cout << "CT preview rendered while topology pending\n";
    previewFrameReported_ = true;
  }
  if (hasGraph)
  {
    const auto [edgeColors, nodeColors] = graphColors();
    graphRenderer_.drawGraph(viewport(graphPos, graphSize), visible_, organ_.minimum, organ_.maximum,
                             0, false, selected_, false, graphView_, {}, {}, {}, false,
                             edgeRibbonWidths(), contextEdges(), edgeColors, nodeColors);
  }

  auto *text = ImGui::GetBackgroundDrawList();
  const auto caption = [&](ImVec2 pos, const char *title) {
    const auto extent = ImGui::CalcTextSize(title);
    text->AddRectFilled({pos.x + 8, pos.y + 4}, {pos.x + extent.x + 16, pos.y + extent.y + 12},
                        IM_COL32(14, 20, 28, 225));
    text->AddText({pos.x + 12, pos.y + 8}, IM_COL32(210, 225, 235, 255), title);
  };
  caption(volumePos, !preview ? "Direct volume rendering" :
                    comparisonDvr_ == 1 ? "Comparison | graph seed support" : "Comparison | basin seed support");
  const std::string sliceTitle = sliceShowsAnalysisField() && source_
      ? "Axial slice | denoised: " + source_->analysisField + " | Ctrl+click to mark comparison seed"
      : "Axial CT | original HU | Ctrl+click to mark comparison seed";
  caption(slicePos, preview ? "Axial CT | Magenta: graph | Amber: basin | Cyan: both" : sliceTitle.c_str());
  char graphTitle[120];
  std::snprintf(graphTitle, sizeof(graphTitle), "%s | %zu points | %s",
                groupedGraph_ ? "Grouped contour tree" : "Topology", visible_.nodes.size(),
                field_ == 2 ? "Local contrast" : mode_ >= 1 && mode_ <= 3 ? "Click a node or arc" : "Click a node");
  caption(graphTitlePos, hasGraph ? graphTitle : busy ? "Computing graph..." : "Compute graph to select a node");
  if (hasGraph) {
    const auto bounds = graphView_.bounds(organ_.minimum, organ_.maximum);
    for (int i = 1; i < 8; ++i) {
      const float value = glm::mix(bounds.z, bounds.w, i / 8.f);
      if (value < organ_.minimum || value > organ_.maximum) continue;
      char tick[48];
      std::snprintf(tick, sizeof(tick), "%.1f %s", value, field_ == 1 ? "mm" : "HU");
      text->AddText({graphTitlePos.x + 4, graphPos.y + graphSize.y * (1.f - i / 8.f) -
                        ImGui::GetFontSize() * .5f}, IM_COL32(210, 225, 235, 255), tick);
    }
  }
  return back;
}
} // namespace topology
