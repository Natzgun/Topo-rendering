#pragma once
#include "topology/graphics/VolumeRenderer.hpp"
#include "topology/medical/IntensityExample.hpp"

namespace topology {
class IntensityView {
public:
  explicit IntensityView(float threshold = 40);
  // -1: stay; 0..4: teaching surface; 6: real CT workspace.
  int frame(int framebufferWidth, int framebufferHeight);

private:
  OrganVolume volume_;
  Graph tree_;
  VolumeRenderer volumeRenderer_;
  Renderer graphRenderer_;
  Camera camera_;
  GraphView2D graphView_;
  SublevelState state_;
  float threshold_ = 40, lastThreshold_ = -1;
  bool playing_ = false, dragging_ = false, moved_ = false;
  int selected_ = -1, slice_ = 12;
};
} // namespace topology
