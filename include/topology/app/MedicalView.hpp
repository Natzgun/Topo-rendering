#pragma once
#include "topology/medical/BranchNavigation.hpp"
#include "topology/graphics/VolumeRenderer.hpp"
#include "topology/medical/VolumeTopology.hpp"
#include "topology/medical/TrilinearContinuousMeasures.hpp"
#include "topology/medical/TrilinearExploration.hpp"
#include "topology/medical/SliceRegion.hpp"
#include "topology/medical/RegionSelection.hpp"
#include "topology/medical/MedicalStudy.hpp"
#include <atomic>
#include <array>
#include <future>
#include <memory>
#include <map>
#include <unordered_map>

namespace topology {
class BasinView;
class MedicalView {
public:
  MedicalView(std::string directory, int organ, int field, int mode,
              int selected, bool fullCT = false, float roiMarginMm = 20.f,
              bool includeRelatedLabels = true, bool autoAnalyze = false,
              bool autoContinuousMeasures = false, int caseNumber = -1,
              std::string ctFile = {}, std::string analysisField = {});
  ~MedicalView();
  bool frame(int framebufferWidth, int framebufferHeight);
  bool ready() const { return loaded_ && !pending_.valid() && !pendingMeasures_.valid(); }
  const std::string &error() const { return error_; }
  bool capturesEscape() const { return capturesEscape_; }
  unsigned linkedSliceMatches() const { return regionMatched_; }
  int selectedElement() const {
    return selected_ < 0 ? -1 : static_cast<int>(visibleNodes_.at(selected_));
  }
  int currentSlice() const { return slice_; }
  int linkedSliceLabel() const { return labelSlice_ ? labelSlice_->label : 0; }
  unsigned linkedSliceSamples() const { return labelSlice_ ? labelSlice_->samples : 0; }
  bool hybridEnabled() const { return hybridSettings_.enabled; }
  // CLI navigation applied once the tree is ready: select the K-th suggested
  // branch (1-based, subtree volume) and optionally export its subtree.
  void scheduleNavigation(int suggestion, bool exportSubtree) {
    pendingSuggestion_ = suggestion, pendingExport_ = exportSubtree;
  }
  std::size_t hybridTriangles() const { return volumeRenderer_.hybridTriangles(); }

private:
  friend struct MedicalExplorationChecks;
  struct Result {
    std::shared_ptr<const MedicalVolume> source;
    std::shared_ptr<const MedicalVolume> analysisSource;
    glm::ivec3 roiOffset{};
    OrganVolume organ;
    Graph graph;
    std::shared_ptr<ContourBranches> branches;
    std::shared_ptr<TrilinearContourTree> trilinear;
    std::shared_ptr<TrilinearExploration> exploration;
    double persistence = 0;
    std::vector<int> criticalSlices, branchSlices;
    bool treeCacheHit = false;
    std::string treeCacheStatus;
    std::string error;
    bool preview = false;
    int roiLabel = 1, intervals = 16;
    float overlap = .35f;
    std::string roiMode;
  };
  void request(bool rebuildTree = false, bool previewOnly = true);
  void requestTree(bool rebuildTree);
  void requestContinuousMeasures();
  void receiveContinuousMeasures();
  void receiveResult();
  void analysisControls();
  void displayControls();
  void basinControls();
  void openBasinReview(VolumeBox box, bool compareGraph = false);
  void receiveBasinReview();
  void updateNodeAppearance();
  void transferEditor(bool heightDisplay, float &center, float &width);
  void hybridEditor();
  void filterGraph();
  void linkSliceRegion();
  void linkGuidedSlice(glm::ivec2 seed);
  void linkSlicePoint(glm::ivec2 sample);
  enum class PointScope { Local, OriginalRegion, Branch };
  struct PointFocus {
    glm::ivec3 seed;
    PointScope scope = PointScope::Local;
    std::vector<unsigned> members;
    float huLow = 0, huHigh = 0, radiusMm = 0;
  };
  void focusSlicePoint(glm::ivec3 seed);
  void applyPointFocus(PointScope scope);
  void clearPointFocus();
  std::optional<PointFocus> pointFocus_;
  float pointHuTolerance_ = 50.f, pointRadiusMm_ = 20.f;
  void explorationEditor();
  void regionSelectionEditor();
  void editRegionSelection(const std::vector<unsigned> &ids, RegionEdit edit, RegionScope scope);
  void applyRegionSelection();
  void clearRegionSelection();
  void updateSelectionHighlights();
  void selectExplorationElement(unsigned id);
  std::vector<unsigned> explorationNeighbors() const;
  void updateRegionHighlights();
  void select(int node);
  void selectBranch(int branch);
  void branchEditor();
  void trilinearBranchEditor();
  void localTrilinearTransferEditor(unsigned branch);
  void localTrilinearTransferPreview(unsigned branch);
  struct PointInspection {
    glm::ivec3 crop{}, original{};
    float hu = 0;
    ContourRegion region;
    unsigned branch = 0, group = 0;
    int tfSource = -1;
  };
  std::optional<PointInspection> inspectPoint(glm::ivec3 crop) const;
  void captureInspectionPoint(glm::ivec3 crop);
  void pointInspectionEditor();
  void anatomicalAppearance();
  void studyEditor();
  void studyCaseEditor();
  void loadStudyCase(int number);
  void setStudySeed(glm::ivec3 cropSeed);
  void deactivateStudyBaseline();
  void applyStudyBaseline(bool connected);
  std::vector<uint8_t> studySelectionMask() const;
  void buildStudyReference();
  void captureStudyRow();
  void studySelectionChanged();
  std::string directory_, error_;
  // Loose CT file (e.g. TotalSegmentator) and analysis field replacing HU.
  std::string ctFile_, analysisField_;
  std::shared_ptr<const MedicalVolume> source_;
  // The trilinear tree borrows this field; keep it separate from the full CT.
  std::shared_ptr<const MedicalVolume> analysisSource_;
  bool fullCT_ = false;
  float roiMarginMm_ = 20.f;
  bool includeRelatedLabels_ = true, customBox_ = false;
  VolumeBox customBounds_, draftBounds_, basinDraft_;
  std::unique_ptr<BasinView> seriesView_, basinReview_;
  std::future<std::unique_ptr<BasinView>> seriesLoad_;
  bool seriesActive_ = false;
  char seriesPath_[1024]{};
  int collection_ = 0;
  std::vector<std::filesystem::path> catalog_;
  int seriesType_ = 1;
  VolumeBox seriesBox_{{0,0,0},{32,32,16}}, calibrationBox_{{0,0,0},{64,64,32}};
  std::future<std::unique_ptr<BasinView>> basinPending_;
  std::string basinSource_, basinError_;
  bool basinActive_ = false;
  int comparisonDvr_ = 0;
  unsigned graphRevision_ = 0, comparisonRevision_ = 0;
  bool comparisonAvailable() const;
  void previewComparison(int choice);
  float plPersistence_ = 20;
  bool autoPlDetail_ = true;
  std::vector<int> criticalSlices_, branchSlices_;
  double computedPlPersistence_ = 0;
  bool groupedGraph_ = false;
  int graphSelectionAnchor_ = -1; // Original critical node across display grouping.
  bool draftFullCT_ = true;
  // 0 = organ ROI, 1 = full CT, 2 = manual box
  int draftRoiMode_ = 0;
  int draftLabel_ = 1;
  bool treeCacheHit_ = false;
  std::string treeCacheStatus_;
  std::future<Result> pending_;
  bool analyzeAfterPreview_ = false, rebuildAfterPreview_ = false;
  bool treePending_ = false, previewFrameReported_ = false;
  struct BuildState {
    std::atomic<bool> cancel{false};
    std::atomic<TrilinearBuildStage> stage{TrilinearBuildStage::Cells};
    std::atomic<std::size_t> completed{0}, total{0};
  };
  std::shared_ptr<BuildState> buildState_;
  OrganVolume organ_;
  Graph graph_, visible_;
  std::shared_ptr<ContourBranches> branches_;
  std::shared_ptr<TrilinearContourTree> trilinear_;
  std::shared_ptr<TrilinearExploration> exploration_;
  std::shared_ptr<TrilinearContinuousMeasures> continuous_;
  std::future<std::shared_ptr<TrilinearContinuousMeasures>> pendingMeasures_;
  std::shared_ptr<const TrilinearContourTree> measuresTree_;
  std::string measuresError_;
  bool autoContinuousMeasures_ = false;
  int trilinearCriterion_ = 0;
  int trilinearConstruction_ =
      static_cast<int>(TrilinearBranchCriterion::SampleSupportHypervolume);
  float trilinearThreshold_ = 0;
  std::unique_ptr<BranchTransfer> branchTransfer_;
  std::vector<unsigned> visibleNodes_, visibleBranches_;
  int selectedBranch_ = -1;
  // WP5 navigation: the trunk is context unless selected explicitly.
  bool trunkSelectable_ = false;
  bool trunkOnClick_ = false; // User option "Select trunk on click" (persistent).
  int visibleBudget_ = 64; // Visible non-trunk branches (user slider), ranked by subtree measure.
  void applyRepresentatives(std::vector<unsigned> representative);
  void expandSelected(unsigned branch, unsigned k);
  std::vector<uint8_t> graphTrunk_; // TTK graphs: graph_ nodes on the min..max path.
  // TTK graphs as a branch hierarchy (same display model as the trilinear tree).
  std::optional<GraphBranchModel> ttkModel_;
  std::vector<unsigned> ttkRepresentative_, selectionMembers_;
  void applyTtkRepresentatives(std::vector<unsigned> representative);
  // Branch colours (nodeTransfers_) are persistent: trilinear branches get a local TF,
  // TTK branches a persistent region material. They stay visible when others are selected.
  void applyNodeColors();
  void coloredBranchList(float columnRight);
  void branchColorPopup(int id);
  std::vector<unsigned> coloredTrilinearBranches_;
  bool ttkTrunkNode(unsigned graphNode) const;
  // Screen layout (ImGui units). The bottom panel grows to fit its controls, so the
  // DVR, slice and graph share whatever height remains.
  struct Layout {
    glm::vec2 volumePos, volumeSize, slicePos, sliceSize, graphTitlePos, graphPos, graphSize,
        controlsPos, controlsSize;
  };
  Layout layout(glm::vec2 size) const;
  float controlsHeight_ = 134;
  // Axial slice: original CT or the denoised analysis field the topology was built on.
  // The denoised view needs a separate analysis field (organ_.renderDensity); otherwise both are the same.
  bool sliceDenoised_ = false;
  bool hasAnalysisField() const { return !organ_.renderDensity.empty(); }
  bool sliceShowsAnalysisField() const { return sliceDenoised_ && hasAnalysisField(); }
  // Assigned branch colours per visible edge and node (alpha 0 = none).
  std::pair<std::vector<glm::vec4>, std::vector<glm::vec4>> graphColors() const;
  // Contrast-weighted size, as the trilinear default (volume alone favours noisy sponges).
  const std::vector<double> &ttkMeasure() const {
    return ttkModel_->subtreeHypervolume.empty() ? ttkModel_->subtreeVolume : ttkModel_->subtreeHypervolume;
  }
  int pendingSuggestion_ = 0;
  bool pendingExport_ = false;
  std::string navigationMessage_, subtreeExportStatus_;
  int suggestionRanking_ = 1, suggestionCount_ = 10; // 0 persistence, 1 subtree volume, 2 hypervolume.
  void reportTrunkClick();
  void suggestionPanel();
  void exportSelectedSubtree();
  std::vector<float> edgeRibbonWidths() const;
  std::vector<uint8_t> contextEdges() const;
  int editingTransferBranch_ = -1; // Original ID; independent of the selection union.
  bool listGroupedBranches_ = false;
  float persistence_ = 0, topologyCenter_ = 0, topologyWidth_ = 1;
  bool topologyRendering_ = true, showBranches_ = false;
  bool showPointInspection_ = false;
  int inspectionTarget_ = -1;
  std::array<std::optional<glm::ivec3>, 2> inspectionPoints_;
  VolumeRenderer volumeRenderer_;
  SegmentationGuide segmentationGuide_;
  HybridSettings hybridSettings_;
  HybridStats hybridStats_;
  std::string hybridError_;
  std::optional<SliceRegion> sliceRegion_;
  std::optional<SliceLabelComponent> labelSlice_;
  std::string labelLinkStatus_;
  bool sliceRegionDragging_ = false;
  glm::ivec2 sliceRegionStart_{};
  std::vector<uint8_t> regionOwners_, regionNodeHighlights_, regionEdgeHighlights_;
  unsigned regionMatched_ = 0;
  std::vector<unsigned> regionMatches_;
  bool openExploration_ = false;
  bool regionalWorkflow_ = true, regionSelectionActive_ = false;
  int regionScope_ = 0;
  RegionSelection regionSelection_;
  std::vector<unsigned> selectedRegionIds_;
  std::size_t selectedRegionSamples_ = 0;
  bool showStudy_ = false, studyBaselineActive_ = false, studyConnected_ = false;
  int caseNumber_ = -1, caseInput_ = 8, referenceLabel_ = 2;
  int computedIntervals_ = 16;
  float computedOverlap_ = .35f;
  std::string computedRoiMode_ = "organ";
  std::vector<int> caseList_;
  std::optional<glm::ivec3> studySeed_;
  glm::ivec3 studySeedInput_{0};
  glm::ivec3 appliedStudySeed_{0};
  float studyHuLow_ = 0, studyHuHigh_ = 100, appliedHuLow_ = 0, appliedHuHigh_ = 100;
  std::vector<uint8_t> studyBaselineMask_;
  std::size_t studyBaselineSamples_ = 0;
  std::optional<LesionReference> studyReference_;
  std::optional<SelectionMetrics> studyMetrics_;
  std::vector<StudyRecord> studyRecords_;
  std::string studyStatus_, studyFingerprint_;
  bool studyUsedReference_ = true;
  double studyTrialStart_ = -1;
  unsigned studyEdits_ = 0;
  char studyTrialName_[128] = "trial";
  char studyNotes_[512] = "";
  char studyExportDirectory_[512] = "out/studies";
  TransferFunction transfer_;
  std::map<int, TransferFunction> nodeTransfers_; // Ordered: stable "Colored branches" list.
  std::map<int, glm::vec4> plMaterials_;
  void uploadPlMaterials();
  VolumeRenderSettings renderSettings_;
  Renderer graphRenderer_;
  Camera camera_;
  GraphView2D graphView_;
  bool showGraph_ = true, graphDragging_ = false, graphMoved_ = false;
  int label_ = 1, field_ = 0, mode_ = 0, intervals_ = 16;
  int selected_ = -1, initialSelection_ = -1, minimumSize_ = 32, slice_ = 0;
  float overlap_ = 0.35f, sweep_ = 0.5f, center_ = 40, width_ = 400,
        opacity_ = 0.35f;
  bool loaded_ = false, band_ = false, playing_ = false;
  bool capturesEscape_ = false;
  bool showLiverContext_ = true;
  float liverContextExtinction_ = .008f;
  double computeMs_ = 0;
  double volumeInteractionUntil_ = 0;
  unsigned graphComponents_ = 0;
  int graphCycles_ = 0;
};
} // namespace topology
