#pragma once
#include "topology/graphics/Renderer.hpp"
#include "topology/medical/Volume.hpp"
#include "topology/graphics/TransferFunction.hpp"

namespace topology {
struct VolumeRenderSettings {
  bool shading = true, jitter = true, smoothMask = true;
  // Fraction of the smallest physical voxel spacing, not index-space distance.
  float stepVoxels = 0.5f;
};

class VolumeRenderer {
public:
  VolumeRenderer();
  ~VolumeRenderer();
  VolumeRenderer(const VolumeRenderer &) = delete;
  VolumeRenderer &operator=(const VolumeRenderer &) = delete;
  void upload(const OrganVolume &volume);
  void transferFunction(const TransferFunction &transfer);
  void select(const OrganVolume &volume, const std::vector<unsigned> *members);
  void draw(Viewport viewport, const Camera &camera, float windowCenter,
            float windowWidth, float opacity, float threshold, float bandWidth,
            bool band, int slice = -1, bool sublevel = false,
            const VolumeRenderSettings &settings = {});

private:
  Shader shader_;
  GLuint textures_[3]{}, transferTexture_ = 0, coverageTexture_ = 0, vao_ = 0;
  glm::mat4 sceneToVoxel_{1};
  glm::mat4 voxelToPatient_{1};
  glm::ivec3 dimensions_{};
  float sliceAspect_ = 1, minimumSpacing_ = 1;
  bool selected_ = false;
};
} // namespace topology
