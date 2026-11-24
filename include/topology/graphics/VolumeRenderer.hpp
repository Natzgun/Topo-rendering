#pragma once
#include "topology/graphics/SegmentationGuide.hpp"
#include "topology/graphics/Renderer.hpp"
#include "topology/medical/Volume.hpp"
#include "topology/graphics/TransferFunction.hpp"
#include "topology/graphics/BranchTransfer.hpp"
#include "topology/graphics/VolumeRenderSettings.hpp"
#include "topology/medical/TrilinearRay.hpp"
#include "topology/graphics/HybridSurfaceRenderer.hpp"
#include <functional>
#include <memory>

namespace topology {
class VolumeRenderer {
public:
  VolumeRenderer();
  ~VolumeRenderer();
  VolumeRenderer(const VolumeRenderer &) = delete;
  VolumeRenderer &operator=(const VolumeRenderer &) = delete;
  void upload(const OrganVolume &volume);
  void segmentationLabels(const std::vector<uint8_t> &labels);
  void segmentationGuide(const SegmentationGuide &guide) { guide_ = guide; }
  void hybridSettings(const HybridSettings &settings) { hybridSettings_ = settings; }
  bool hybridSupported() const { return HybridSurfaceRenderer::supported(); }
  HybridStats hybridStats() const { return hybrid_ ? hybrid_->stats() : HybridStats{}; }
  std::size_t hybridTriangles() const { return hybrid_ ? hybrid_->triangles() : 0; }
  // Custom triangle surfaces must use this uploaded CT's cropped voxel frame.
  void hybridSurfaces(const std::vector<LabelSurfaceVertex> &vertices);
  void transferFunction(const TransferFunction &transfer);
  void nodeTransfer(const TransferFunction *transfer);
  void anatomicalContext(bool enabled, float extinction) {
    contextEnabled_ = enabled;
    contextExtinction_ = extinction;
  }
  void select(const OrganVolume &volume, const std::vector<unsigned> *members,
              bool tintVolume = true);
  // Categorical groups at native centres: 0 is global material; 1..N name
  // rows with RGB and peak extinction (mm^-1) over the original signal.
  void discreteMaterials(const std::vector<unsigned> &groups, const std::vector<glm::vec4> &materials);
  void selectBranch(int branch) {
    selectedBranch_ = branch;
    branchSelectionActive_ = false;
  }
  // Original branch IDs, independent of TF inheritance/display representatives.
  void selectBranches(const std::vector<uint8_t> &mask);
  // Borrowed objects must outlive the renderer's trilinear mode.
  void topology(const TrilinearContourTree &tree, const TrilinearExploration &exploration,
                const BranchTransfer &transfer);
  void branchTransfer(const TrilinearExploration &exploration, const BranchTransfer &transfer);
  // Explicit snapshot upload; null restores the original scalar field.
  void cancellation(const TrilinearCancellation *state);
  // x display value, y blend, z tube ID (-1 absent), w original branch.
  // Branch -2 remains an explicit uncertified classification.
  glm::vec4 cancellationGpu(glm::vec3 indexPosition);
  void topologyEnabled(bool enabled) {
    topologyEnabled_ = enabled && branchCount_ > 0;
  }
  // GPU query uses exactly the same classifier and visibility as rendering.
  glm::vec2 classify(glm::vec3 cropPosition);
  // -2 means uncertified GPU arithmetic; classify() resolves that query on CPU.
  glm::vec2 classifyGpu(glm::vec3 indexPosition);
  // Native material query for CPU/GPU parity; vec4(-1) is uncertified.
  glm::vec4 materialGpu(glm::vec3 indexPosition, float centerHu, float widthHu);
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
  void configureRendering(const Shader &program, const VolumeRenderSettings &settings);
  void bindTextures(const Shader &program);
  void prepareRayQuery(glm::vec2 uv, Viewport viewport, int mode);
  Shader shader_;
  std::unique_ptr<Shader> hybridShader_;
  std::unique_ptr<HybridSurfaceRenderer> hybrid_;
  HybridSettings hybridSettings_;
  std::vector<uint8_t> surfaceLabels_;
  bool surfacesUploaded_ = false;
  GLuint textures_[3]{}, transferTexture_ = 0, coverageTexture_ = 0, vao_ = 0;
  GLuint lightingFieldTexture_ = 0, nodeTransferTexture_ = 0;
  bool hasNodeTransfer_ = false;
  GLuint anatomicalContextTexture_ = 0;
  GLuint segmentationTexture_ = 0;
  bool hasSegmentation_ = false;
  SegmentationGuide guide_;
  bool hasAnatomicalContext_ = false, contextEnabled_ = true;
  float contextExtinction_ = .008f;
  glm::mat4 sceneToVoxel_{1};
  glm::mat4 voxelToPatient_{1};
  glm::ivec3 dimensions_{};
  float sliceAspect_ = 1, minimumSpacing_ = 1;
  bool selected_ = false, tintVolumeSelection_ = true;
  GLuint topologyTextures_[3]{}, topologyBuffers_[2]{};
  GLuint renderTexture_ = 0; // Displayed HU (original CT); densityTexture keeps the analysis field.
  bool separateRenderField_ = false;
  GLuint discreteGroups_ = 0, discreteMaterials_ = 0, discreteBuffer_ = 0;
  bool hasDiscreteMaterials_ = false;
  const TrilinearContourTree *trilinearTree_ = nullptr;
  const TrilinearExploration *trilinearExploration_ = nullptr;
  const BranchTransfer *trilinearTransfer_ = nullptr;
  TransferFunction globalTransfer_;
  bool nativeUniformMaterial_ = false;
  GLuint cancellationTexture_ = 0, cancellationBuffer_ = 0;
  std::unique_ptr<TrilinearCancellation> cancellation_;
  GLuint branchSelectionTexture_ = 0, branchSelectionBuffer_ = 0;
  bool branchSelectionActive_ = false;
  std::vector<uint8_t> branchSelection_;
  void uploadBranchTransfer(const ContourBranches &branches, const BranchTransfer &transfer,
                           const std::function<glm::vec3(unsigned)> &heightBounds);
  int cpuTrilinearPick(glm::vec2 uv, Viewport viewport, const Camera &camera,
                      float center, float width, float opacity, int slice,
                      const VolumeRenderSettings &settings) const;
  TrilinearRayResult cpuTrilinearRay(glm::vec2 uv, Viewport viewport, const Camera &camera,
      float center, float width, float opacity, const VolumeRenderSettings &settings) const;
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
