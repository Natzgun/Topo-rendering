#pragma once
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
#include <unordered_map>

namespace topology {
class MedicalView {
public:
  MedicalView(std::string directory, int organ, int field, int mode,
              int selected, bool fullCT = false, float roiMarginMm = 20.f,
              bool includeRelatedLabels = true, bool autoAnalyze = false,
              bool autoContinuousMeasures = false, int caseNumber = -1);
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
  std::shared_ptr<const MedicalVolume> source_;
  // The trilinear tree borrows this field; keep it separate from the full CT.
  std::shared_ptr<const MedicalVolume> analysisSource_;
  bool fullCT_ = false;
  float roiMarginMm_ = 20.f;
  bool includeRelatedLabels_ = true, customBox_ = false;
  VolumeBox customBounds_, draftBounds_;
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
  std::unordered_map<int, TransferFunction> nodeTransfers_;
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
