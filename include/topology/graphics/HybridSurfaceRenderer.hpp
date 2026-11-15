#pragma once
#include "topology/graphics/Renderer.hpp"
#include "topology/graphics/SegmentationGuide.hpp"
#include "topology/medical/LabelSurface.hpp"

namespace topology {
struct HybridSettings {
  bool enabled = false, volume = true, surfaces = true;
  float opacity = .35f;
  unsigned memoryMiB = 128;
};
struct HybridStats {
  unsigned fragments = 0, overflow = 0, longLists = 0;
};
// Geometry capture pass of Palma et al. (2025). Resolve is part of volume.frag.
// Bounded allocations and lists are diagnosed, never silently truncated.
class HybridSurfaceRenderer {
public:
  static bool supported();
  HybridSurfaceRenderer();
  ~HybridSurfaceRenderer();
  HybridSurfaceRenderer(const HybridSurfaceRenderer &) = delete;
  HybridSurfaceRenderer &operator=(const HybridSurfaceRenderer &) = delete;
  void upload(const std::vector<LabelSurfaceVertex> &vertices);
  void capture(Viewport viewport, const glm::mat4 &voxelToClip,
               const HybridSettings &settings, const SegmentationGuide &materials);
  void bind() const;
  HybridStats stats() const;
  std::size_t triangles() const { return vertexCount_ / 3; }
private:
  Shader shader_;
  GLuint vao_ = 0, vertices_ = 0, heads_ = 0, nodes_ = 0, counters_ = 0, clearFbo_ = 0;
  int width_ = 0, height_ = 0;
  unsigned capacity_ = 0;
  GLsizei vertexCount_ = 0;
  void resize(int width, int height, unsigned memoryMiB);
};
} // namespace topology
