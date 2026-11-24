#pragma once
#include "topology/medical/BasinNavigation.hpp"
#include "topology/graphics/VolumeRenderer.hpp"
#include "topology/medical/VolumeTopology.hpp"
#include <array>
#include <future>
#include <memory>

namespace topology {
struct GraphSupportSnapshot {
  glm::ivec3 seed; // Native source indices, not crop indices.
  std::string method;
  std::vector<uint8_t> mask; // Binary x-fast mask in the identical analysis box.
};

struct BasinViewOptions {
  std::filesystem::path image;
  std::optional<ResearchSequence> sequence;
  std::optional<unsigned> channel;
  std::optional<VolumeBox> roi, calibration;
  bool zeroBackground = false;
  std::optional<GraphSupportSnapshot> graphSupport;
};

class BasinView {
public:
  explicit BasinView(const BasinViewOptions &options, bool autoCompute);
  ~BasinView();
  bool frame(bool embedded = false);
  bool ready() const { return !pending_.valid() && !pendingSweep_.valid(); }
  const std::string &error() const { return error_; }
  bool comparisonReady() const { return renderer_ && !comparison_.empty(); }
  void drawComparisonDvr(Viewport viewport, const Camera &camera, const TransferFunction &tf,
                         float center, float width, float opacity, bool basin, VolumeRenderSettings settings);
  std::optional<int> disagreementSlice() const { return disagreementSlice_; }
  void drawComparisonContours(int localSlice, glm::vec2 position, glm::vec2 size, float aspectCorrection) const;
private:
  friend struct BasinViewChecks;
  friend struct MedicalExplorationChecks;
  void compute();
  void drawSlice();
  void drawGraph();
  void drawLeakInspector();
  void updateGraphComparison();
  void drawGraphComparison();
  std::optional<GraphSupportSnapshot> graphSupport_;
  std::vector<uint8_t> comparison_;
  std::optional<int> disagreementSlice_;
  std::array<std::size_t, 4> comparisonCounts_{};
  bool showComparison_ = false;
  int comparisonFocus_ = 0;
  std::optional<TransferFunction> comparisonTf_;
  void setLeakMark(glm::ivec3 point);
  void startLeakSweep();
  void receiveLeakSweep();
  bool vetoed(std::optional<unsigned> candidate = {}) const;
  enum class Mark { None, Target, Neighbor };
  struct LeakSweep {
    std::optional<BasinLeak> first;
    bool constant = false;
  };
  static constexpr std::array<double, 4> qs_{0, .02, .05, .10};
  Mark markMode_ = Mark::None;
  bool showLeakCut_ = false;
  std::optional<glm::ivec3> positive_, negative_;
  std::optional<LeakSweep> leakSweep_;
  std::future<LeakSweep> pendingSweep_;
  std::optional<int> beforeLeakSlice_;
  std::string leakError_;
  void selectRegion(unsigned region);
  void goTo(std::optional<int> slice);
  void uploadSlice();
  void drawDvr();
  void drawMaterials();
  void uploadMaterials();
  void exportReview();
  void confirmMaterial(bool reassign);
  std::vector<unsigned> selectedMembers() const;

  std::shared_ptr<const ResearchSeries> series_;
  ResearchNormalization normalization_;
  VolumeBox roi_;
  std::optional<VolumeBox> calibration_;
  std::future<BasinPartition> pending_;
  std::optional<BasinPartition> partition_;
  std::optional<BasinNavigation> navigation_;
  std::string error_, decision_;
  int slice_ = 0, qIndex_ = 0, regionInput_ = 0;
  bool pinned_ = false, contours_ = true, dirty_ = true;
  glm::ivec2 seedInput_{};
  GLuint texture_ = 0;
  float low_ = 0, high_ = 0;
  OrganVolume renderVolume_;
  std::future<Graph> contourJob_;
  Graph contour_;
  std::vector<unsigned> arcOrder_;
  std::vector<glm::vec2> graphPositions_;
  std::vector<int> sampleArc_;
  int algorithm_ = 0;
  int contourRow_ = 0, pinnedArc_ = -1;
  bool contourMode_ = false, contourDirty_ = true;
  std::unique_ptr<VolumeRenderer> renderer_;
  Camera camera_;
  GLuint framebuffer_ = 0, dvrTexture_ = 0;
  glm::ivec2 renderSize_{};
  int contextMode_ = 0;
  float focusTransmittance_ = .65f;
  bool materialDirty_ = true, inspectOpaque_ = false, opaqueUploaded_ = false;
  struct Materials {
    std::vector<unsigned> basinGroups;
    std::vector<glm::vec4> rows;
  } materials_;
  std::optional<Materials> previousMaterials_;
  std::vector<unsigned> conflict_, reviewed_;
  std::array<char, 512> exportParent_{};
  std::string exportStatus_;
  std::string sourceSha256_;
};
} // namespace topology
