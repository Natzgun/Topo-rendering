#pragma once
#include "topology/graphics/VolumeRenderer.hpp"
#include "topology/medical/VolumeTopology.hpp"
#include "topology/medical/TrilinearContinuousMeasures.hpp"
#include "topology/medical/SliceRegion.hpp"
#include <atomic>
#include <future>
#include <memory>

namespace topology {
class MedicalView {
public:
  MedicalView(std::string directory, int organ, int field, int mode,
              int selected, bool fullCT = false, float roiMarginMm = 20.f,
              bool includeRelatedLabels = true, bool autoAnalyze = false,
              bool autoContinuousMeasures = false);
  ~MedicalView();
  bool frame(int framebufferWidth, int framebufferHeight);
  bool ready() const { return loaded_ && !pending_.valid() && !pendingMeasures_.valid(); }
  const std::string &error() const { return error_; }
  bool capturesEscape() const { return capturesEscape_; }
  unsigned linkedSliceMatches() const { return regionMatched_; }

private:
  struct Result {
    std::shared_ptr<const MedicalVolume> source;
    std::shared_ptr<const MedicalVolume> analysisSource;
    glm::ivec3 roiOffset{};
    OrganVolume organ;
    Graph graph;
    std::shared_ptr<ContourSegmentation> segmentation;
    std::shared_ptr<ContourBranches> branches;
    std::shared_ptr<TrilinearContourTree> trilinear;
    std::shared_ptr<TrilinearExploration> exploration;
    bool treeCacheHit = false;
    std::string treeCacheStatus;
    std::string error;
    bool preview = false;
  };
  void request(bool rebuildTree = false, bool previewOnly = true);
  void requestTree(bool rebuildTree);
  void requestContinuousMeasures();
  void receiveContinuousMeasures();
  void receiveResult();
  void analysisControls();
  void displayControls(float range);
  void transferEditor(bool heightDisplay, float &center, float &width);
  void qualityEditor();
  void filterGraph();
  void linkSliceRegion();
  void updateRegionHighlights();
  void select(int node);
  void selectBranch(int branch);
  void branchEditor();
  void trilinearBranchEditor();
  void anatomicalAppearance();
  std::string directory_, error_;
  std::shared_ptr<const MedicalVolume> source_;
  // The trilinear tree borrows this field; keep it separate from the full CT.
  std::shared_ptr<const MedicalVolume> analysisSource_;
  bool fullCT_ = false;
  float roiMarginMm_ = 20.f;
  bool includeRelatedLabels_ = true, customBox_ = false;
  VolumeBox customBounds_;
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
  std::shared_ptr<ContourSegmentation> segmentation_;
  std::shared_ptr<ContourBranches> branches_;
  std::shared_ptr<TrilinearContourTree> trilinear_;
  std::shared_ptr<TrilinearExploration> exploration_;
  std::shared_ptr<TrilinearContinuousMeasures> continuous_;
  std::future<std::shared_ptr<TrilinearContinuousMeasures>> pendingMeasures_;
  std::shared_ptr<const TrilinearContourTree> measuresTree_;
  std::string measuresError_;
  bool autoContinuousMeasures_ = false;
  int trilinearCriterion_ = 0;
  float trilinearThreshold_ = 0;
  std::unique_ptr<BranchTransfer> branchTransfer_;
  std::vector<unsigned> visibleNodes_, visibleBranches_;
  int selectedBranch_ = -1;
  float persistence_ = 0, topologyCenter_ = 0, topologyWidth_ = 1;
  bool topologyRendering_ = true, showBranches_ = false;
  VolumeRenderer volumeRenderer_;
  SegmentationGuide segmentationGuide_;
  std::optional<SliceRegion> sliceRegion_;
  bool sliceRegionDragging_ = false;
  glm::ivec2 sliceRegionStart_{};
  std::vector<uint8_t> regionOwners_, regionNodeHighlights_, regionEdgeHighlights_;
  unsigned regionMatched_ = 0;
  TransferFunction transfer_;
  VolumeRenderSettings renderSettings_;
  Renderer graphRenderer_;
  Camera camera_;
  Camera graphCamera_;
  GraphView2D graphView_;
  std::vector<glm::vec3> graphPositions_;
  bool graph3D_ = false, graphDragging_ = false, graphMoved_ = false;
  int label_ = 1, field_ = 0, mode_ = 0, intervals_ = 16;
  int selected_ = -1, initialSelection_ = -1, minimumSize_ = 0, slice_ = 0;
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
