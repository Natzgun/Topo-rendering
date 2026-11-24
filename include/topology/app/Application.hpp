#pragma once
#include "topology/app/Gui.hpp"
#include "topology/graphics/Renderer.hpp"
#include "topology/topology/Mapper.hpp"
#include "topology/app/MedicalView.hpp"
#include "topology/app/IntensityView.hpp"
#include "topology/app/BasinView.hpp"
#include <string>

namespace topology {

struct RunOptions {
  bool smokeTest = false;
  int frames = 0;
  std::string screenshot;
  Shape shape = Shape::VerticalTorus;
  bool mapper = false;
  bool medical = false;
  bool contour = false;
  bool intensityExample = false;
  float huThreshold = 40;
  std::string ctDirectory = TOPOLOGY_CT_DIR;
  std::string ctFile, analysisField; // Loose CT (TotalSegmentator) and analysis field.
  int selectSuggestion = 0;            // 1-based rank of a suggested branch (0 = none).
  bool exportSubtree = false;
  int organ = 1, field = 0, medicalMode = 5, selectedNode = -1;
  int ctCase = -1;
  bool fullCT = true;
  float roiMarginMm = 20.f;
  bool includeRelatedLabels = true;
  bool ctPreview = false, ctAnalyze = false;
  bool ctContinuousMeasures = false;
  BasinViewOptions basin;
};

class Application {
public:
  explicit Application(RunOptions options);
  int run();

private:
  struct Rect {
    float x, y, width, height;
  };
  void rebuildSurface();
  void rebuildMapper();
  void selectNode(int node);
  void drawHeader(float width);
  void drawControls(float width, float height);
  void drawPanelTitles(float width);
  void handleInput();
  void drawGraphLabels();
  void updateLevelSet();
  void capture(const std::string &path, int width, int height) const;
  Viewport viewport(Rect rect, int framebufferWidth,
                    int framebufferHeight) const;
  const Graph &graph() const { return mapperMode_ ? mapperGraph_ : reebGraph_; }
  float height() const {
    return glm::mix(mesh_.minHeight, mesh_.maxHeight, sweep_);
  }

  RunOptions options_;
  // Members are destroyed in reverse order: the GL context outlives its
  // resources.
  Window window_;
  Gui gui_;
  Renderer renderer_;
  Camera camera_;
  Shape shape_;
  SurfaceMesh mesh_;
  Graph reebGraph_, mapperGraph_;
  LevelSet level_;
  MapperParameters mapperParameters_;
  Rect surfaceRect_{}, graphRect_{};
  float sweep_ = 0.57f;
  float lastHeight_ = -1000;
  float speed_ = 0.12f;
  bool playing_ = false;
  bool mapperMode_ = false;
  bool contourMode_ = false;
  bool medicalMode_ = false;
  std::unique_ptr<MedicalView> medical_;
  bool intensityMode_ = false;
  std::unique_ptr<IntensityView> intensity_;
  std::unique_ptr<BasinView> basin_;
  bool showPlane_ = true;
  bool wireframe_ = false;
  bool progressive_ = true;
  bool dimSurface_ = false;
  int selected_ = -1;
  int quality_ = 1;
};

} // namespace topology
