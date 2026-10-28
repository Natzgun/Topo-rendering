#pragma once
#include "topology/graphics/Renderer.hpp"
#include "topology/medical/Volume.hpp"
#include "topology/graphics/TransferFunction.hpp"
#include "topology/graphics/BranchTransfer.hpp"

namespace topology {
struct VolumeRenderSettings {
  bool shading = true, jitter = true, smoothMask = true;
  // Fraction of the smallest physical voxel spacing, not index-space distance.
  float stepVoxels = 0.5f;
  // Display-only controls. No CT, segmentation or scalar topology is modified.
  float contextOpacity = 1.f;
  bool revealFocus = false, shadows = false;
  float focusTransmittance = 0.65f;
  float shadowDistanceMm = 30.f, shadowStrength = 0.65f;
  float ambient = 0.35f;
  bool smoothNormals = false, ambientOcclusion = false,
       linearCompositing = false;
  float normalRadiusMm = 1.5f, aoDistanceMm = 4.f, aoStrength = 0.35f;

  static VolumeRenderSettings anatomical() {
    VolumeRenderSettings settings;
    settings.stepVoxels = 0.25f;
    settings.smoothNormals = settings.shadows = settings.ambientOcclusion =
        true;
    settings.linearCompositing = true;
    settings.ambient = 0.5f;
    settings.shadowStrength = 0.4f;
    settings.shadowDistanceMm = 20.f;
    return settings;
  }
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
  void topology(const ContourSegmentation &segmentation,
                const ContourBranches &branches);
  void branchTransfer(const ContourSegmentation &segmentation,
                      const ContourBranches &branches,
                      const BranchTransfer &transfer);
  void selectBranch(int branch) { selectedBranch_ = branch; }
  void topologyEnabled(bool enabled) {
    topologyEnabled_ = enabled && branchCount_ > 0;
  }
  // GPU query uses exactly the same classifier and visibility as rendering.
  glm::vec2 classify(glm::vec3 cropPosition);
  int pick(glm::vec2 uv, Viewport viewport, const Camera &camera, float center,
           float width, float opacity, int slice,
           const VolumeRenderSettings &settings, float threshold = 0,
           float bandWidth = 0, bool band = false);
  // x: transmittance at first nontransparent focus sample (-1 if absent),
  // y: accumulated opacity, z: foreground scale, w: focus encountered.
  glm::vec4 visibility(glm::vec2 uv, Viewport viewport, const Camera &camera,
                       float center, float width, float opacity,
                       const VolumeRenderSettings &settings);
  void draw(Viewport viewport, const Camera &camera, float windowCenter,
            float windowWidth, float opacity, float threshold, float bandWidth,
            bool band, int slice = -1, bool sublevel = false,
            const VolumeRenderSettings &settings = {});

private:
  void configureRendering(const VolumeRenderSettings &settings);
  void bindTextures();
  void prepareRayQuery(glm::vec2 uv, Viewport viewport, int mode);
  Shader shader_;
  GLuint textures_[3]{}, transferTexture_ = 0, coverageTexture_ = 0, vao_ = 0;
  GLuint lightingScalarTexture_ = 0;
  glm::mat4 sceneToVoxel_{1};
  glm::mat4 voxelToPatient_{1};
  glm::ivec3 dimensions_{};
  float sliceAspect_ = 1, minimumSpacing_ = 1;
  bool selected_ = false;
  GLuint topologyTextures_[4]{}, topologyBuffers_[2]{};
  bool topologyEnabled_ = false;
  int branchCount_ = 0, selectedBranch_ = -1, queryMode_ = 0;
  glm::vec3 queryPosition_{};
  glm::vec2 pickUv_{}, pickPixel_{};
  float queryThreshold_ = 0, queryBandWidth_ = 0;
  bool queryBand_ = false;
  glm::vec4 query(const Camera &camera, float center, float width,
                  float opacity, int slice,
                  const VolumeRenderSettings &settings, Viewport viewport);
};
} // namespace topology
