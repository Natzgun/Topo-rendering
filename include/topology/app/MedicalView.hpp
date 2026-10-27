#pragma once
#include "topology/graphics/VolumeRenderer.hpp"
#include "topology/medical/VolumeTopology.hpp"
#include <future>
#include <memory>

namespace topology {
class MedicalView {
public:
  MedicalView(std::string directory, int organ, int field, int mode,
              int selected);
  bool frame(int framebufferWidth, int framebufferHeight);
  bool ready() const { return loaded_ && !pending_.valid(); }
  const std::string &error() const { return error_; }

private:
  struct Result {
    std::shared_ptr<const MedicalVolume> source;
    OrganVolume organ;
    Graph graph;
    std::string error;
  };
  void request();
  void filterGraph();
  void select(int node);
  std::string directory_, error_;
  std::shared_ptr<const MedicalVolume> source_;
  std::future<Result> pending_;
  OrganVolume organ_;
  Graph graph_, visible_;
  VolumeRenderer volumeRenderer_;
  TransferFunction transfer_;
  VolumeRenderSettings renderSettings_;
  Renderer graphRenderer_;
  Camera camera_;
  Camera graphCamera_;
  GraphView2D graphView_;
  std::vector<glm::vec3> graphPositions_;
  bool graph3D_ = false, graphDragging_ = false, graphMoved_ = false;
  int label_ = 1, field_ = 0, mode_ = 0, intervals_ = 16;
  int selected_ = -1, initialSelection_ = -1, minimumSize_ = 32, slice_ = 0;
  float overlap_ = 0.35f, sweep_ = 0.5f, center_ = 40, width_ = 400,
        opacity_ = 0.35f;
  bool loaded_ = false, band_ = false, playing_ = false;
  double computeMs_ = 0;
  unsigned graphComponents_ = 0;
  int graphCycles_ = 0;
};
} // namespace topology
