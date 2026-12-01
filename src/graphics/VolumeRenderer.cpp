#include "topology/graphics/VolumeRenderer.hpp"
#include "topology/graphics/VolumeLighting.hpp"
#include "../medical/TrilinearExact.hpp"
#include <glm/gtc/matrix_transform.hpp>
#include <algorithm>
#include <stdexcept>

namespace topology {
namespace {
void bindTexture(const Shader &shader, const char *uniform, int unit,
                 GLenum target, GLuint texture) {
  glActiveTexture(GL_TEXTURE0 + unit);
  glBindTexture(target, texture);
  shader.set(uniform, unit);
}
} // namespace

VolumeRenderer::VolumeRenderer()
    : shader_(std::string(TOPOLOGY_SHADER_DIR) + "/volume.vert",
              std::string(TOPOLOGY_SHADER_DIR) + "/volume.frag") {
  glGenVertexArrays(1, &vao_);
  glGenTextures(3, textures_);
  glGenTextures(1, &transferTexture_);
  glGenTextures(1, &nodeTransferTexture_);
  glGenTextures(1, &coverageTexture_);
  glGenTextures(1, &lightingFieldTexture_);
  glGenTextures(1, &anatomicalContextTexture_);
  glGenTextures(1, &segmentationTexture_);
  glGenTextures(1, &renderTexture_);
  glGenTextures(3, topologyTextures_);
  glGenBuffers(2, topologyBuffers_);
  glGenTextures(1, &branchSelectionTexture_);
  glGenBuffers(1, &branchSelectionBuffer_);
  cancellation(nullptr);
  selectBranches({});
  transferFunction(TransferFunction{});
}
VolumeRenderer::~VolumeRenderer() {
  glDeleteTextures(1, &discreteGroups_);
  glDeleteTextures(1, &renderTexture_);
  glDeleteTextures(1, &discreteMaterials_);
  glDeleteBuffers(1, &discreteBuffer_);
  glDeleteTextures(1, &cancellationTexture_);
  glDeleteBuffers(1, &cancellationBuffer_);
  glDeleteTextures(1, &branchSelectionTexture_);
  glDeleteBuffers(1, &branchSelectionBuffer_);
  glDeleteTextures(3, textures_);
  glDeleteTextures(1, &transferTexture_);
  glDeleteTextures(1, &nodeTransferTexture_);
  glDeleteTextures(1, &coverageTexture_);
  glDeleteTextures(1, &lightingFieldTexture_);
  glDeleteTextures(1, &anatomicalContextTexture_);
  glDeleteTextures(1, &segmentationTexture_);
  glDeleteTextures(3, topologyTextures_);
  glDeleteBuffers(2, topologyBuffers_);
  glDeleteVertexArrays(1, &vao_);
}
void VolumeRenderer::transferFunction(const TransferFunction &transfer) {
  globalTransfer_ = transfer;
  const auto table = transfer.table();
  glActiveTexture(GL_TEXTURE3);
  glBindTexture(GL_TEXTURE_1D, transferTexture_);
  glTexParameteri(GL_TEXTURE_1D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
  glTexParameteri(GL_TEXTURE_1D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
  glTexParameteri(GL_TEXTURE_1D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
  glTexImage1D(GL_TEXTURE_1D, 0, GL_RGBA32F, static_cast<GLsizei>(table.size()),
               0, GL_RGBA, GL_FLOAT, table.data());
  glActiveTexture(GL_TEXTURE0);
}
void VolumeRenderer::nodeTransfer(const TransferFunction *transfer) {
  hasNodeTransfer_ = transfer != nullptr;
  if (!transfer) return;
  const auto table = transfer->table();
  glActiveTexture(GL_TEXTURE14);
  glBindTexture(GL_TEXTURE_1D, nodeTransferTexture_);
  glTexParameteri(GL_TEXTURE_1D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
  glTexParameteri(GL_TEXTURE_1D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
  glTexParameteri(GL_TEXTURE_1D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
  glTexImage1D(GL_TEXTURE_1D, 0, GL_RGBA32F, static_cast<GLsizei>(table.size()),
               0, GL_RGBA, GL_FLOAT, table.data());
  glActiveTexture(GL_TEXTURE0);
}
void VolumeRenderer::upload(const OrganVolume &volume) {
  if (cancellation_) cancellation(nullptr);
  hasDiscreteMaterials_ = false;
  surfaceLabels_.clear();
  surfacesUploaded_ = false;
  hasSegmentation_ = false;
  trilinearTree_ = nullptr;
  trilinearExploration_ = nullptr;
  trilinearTransfer_ = nullptr;
  nativeUniformMaterial_ = false;
  topologyEnabled_ = false;
  branchCount_ = 0;
  selectedBranch_ = -1;
  branchSelectionActive_ = false;
  branchSelection_.clear();
  dimensions_ = volume.dimensions;
  hasAnatomicalContext_ = !volume.contextMask.empty();
  if (hasAnatomicalContext_ && volume.contextMask.size() != volume.mask.size())
    throw std::invalid_argument("Anatomical context dimensions differ from organ mask");
  voxelToPatient_ = volume.voxelToPatient;
  minimumSpacing_ = std::min({glm::length(glm::vec3(voxelToPatient_[0])),
                              glm::length(glm::vec3(voxelToPatient_[1])),
                              glm::length(glm::vec3(voxelToPatient_[2]))});
  GLint maxSize = 0;
  glGetIntegerv(GL_MAX_3D_TEXTURE_SIZE, &maxSize);
  for (int a = 0; a < 3; ++a)
    if (dimensions_[a] > maxSize)
      throw std::runtime_error("Organ exceeds GPU 3D texture size");
  glm::vec3 low(1e30f), high(-1e30f);
  for (int z : {0, 1})
    for (int y : {0, 1})
      for (int x : {0, 1}) {
        const auto p = glm::vec3(
            volume.voxelToPatient *
            glm::vec4(glm::vec3(x, y, z) * glm::vec3(dimensions_) - 0.5f, 1));
        low = glm::min(low, p);
        high = glm::max(high, p);
      }
  const auto extent = high - low;
  const float scale = 3.2f / std::max({extent.x, extent.y, extent.z});
  const auto patientToScene =
      glm::rotate(glm::mat4(1), glm::radians(-90.f), glm::vec3(1, 0, 0)) *
      glm::scale(glm::mat4(1), glm::vec3(scale)) *
      glm::translate(glm::mat4(1), -(low + high) * 0.5f);
  sceneToVoxel_ = glm::inverse(patientToScene * volume.voxelToPatient);
  sliceAspect_ =
      glm::length(glm::vec3(volume.voxelToPatient[0])) * dimensions_.x /
      (glm::length(glm::vec3(volume.voxelToPatient[1])) * dimensions_.y);
  glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
  for (int i = 0; i < 3; ++i) {
    glActiveTexture(GL_TEXTURE0 + i);
    glBindTexture(GL_TEXTURE_3D, textures_[i]);
    glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER,
                    i == 0 ? GL_LINEAR : GL_NEAREST);
    glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER,
                    i == 0 ? GL_LINEAR : GL_NEAREST);
    for (GLenum axis :
         {GL_TEXTURE_WRAP_S, GL_TEXTURE_WRAP_T, GL_TEXTURE_WRAP_R})
      glTexParameteri(GL_TEXTURE_3D, axis, GL_CLAMP_TO_EDGE);
    glTexImage3D(
        GL_TEXTURE_3D, 0, i == 1 ? GL_R8 : GL_R32F, dimensions_.x,
        dimensions_.y, dimensions_.z, 0, GL_RED,
        i == 1 ? GL_UNSIGNED_BYTE : GL_FLOAT,
        i == 1 ? static_cast<const void *>(volume.mask.data())
               : static_cast<const void *>(i == 0 ? volume.density.data()
                                                   : (volume.scalar.empty() ? volume.density.data() : volume.scalar.data())));
  }
  // Displayed HU: the original CT when density holds an analysis field. The
  // trilinear classification keeps sampling densityTexture (the field).
  if (!volume.renderDensity.empty() && volume.renderDensity.size() != volume.density.size())
    throw std::invalid_argument("Render HU and analysis field dimensions differ");
  separateRenderField_ = !volume.renderDensity.empty();
  glActiveTexture(GL_TEXTURE16);
  glBindTexture(GL_TEXTURE_3D, renderTexture_);
  glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
  glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
  for (GLenum axis : {GL_TEXTURE_WRAP_S, GL_TEXTURE_WRAP_T, GL_TEXTURE_WRAP_R})
    glTexParameteri(GL_TEXTURE_3D, axis, GL_CLAMP_TO_EDGE);
  glTexImage3D(GL_TEXTURE_3D, 0, GL_R32F, dimensions_.x, dimensions_.y, dimensions_.z, 0, GL_RED, GL_FLOAT,
               volume.renderDensity.empty() ? volume.density.data() : volume.renderDensity.data());
  // Rendering coverage is independent of the discrete organ/ROI codes.
  std::vector<uint8_t> coverage(volume.mask.size());
  std::transform(volume.mask.begin(), volume.mask.end(), coverage.begin(),
                 [](uint8_t value) { return value ? 255 : 0; });
  glActiveTexture(GL_TEXTURE4);
  glBindTexture(GL_TEXTURE_3D, coverageTexture_);
  glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
  glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
  for (GLenum axis : {GL_TEXTURE_WRAP_S, GL_TEXTURE_WRAP_T, GL_TEXTURE_WRAP_R})
    glTexParameteri(GL_TEXTURE_3D, axis, GL_CLAMP_TO_EDGE);
  glTexImage3D(GL_TEXTURE_3D, 0, GL_R8, dimensions_.x, dimensions_.y,
               dimensions_.z, 0, GL_RED, GL_UNSIGNED_BYTE, coverage.data());
  if (hasAnatomicalContext_) {
    std::vector<uint8_t> context(volume.contextMask.size());
    std::transform(volume.contextMask.begin(), volume.contextMask.end(), context.begin(),
                   [](uint8_t value) { return value ? 255 : 0; });
    glActiveTexture(GL_TEXTURE12);
    glBindTexture(GL_TEXTURE_3D, anatomicalContextTexture_);
    glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    for (GLenum axis : {GL_TEXTURE_WRAP_S, GL_TEXTURE_WRAP_T, GL_TEXTURE_WRAP_R})
      glTexParameteri(GL_TEXTURE_3D, axis, GL_CLAMP_TO_EDGE);
    glTexImage3D(GL_TEXTURE_3D, 0, GL_R8, dimensions_.x, dimensions_.y,
                 dimensions_.z, 0, GL_RED, GL_UNSIGNED_BYTE, context.data());
  }
  // A normalized, organ-weighted Gaussian field is used for shading only.
  // The trilinear interpolant, thresholds and native source arrays remain unchanged.
  const auto lighting = volumeLightingField(volume);
  glActiveTexture(GL_TEXTURE9);
  glBindTexture(GL_TEXTURE_3D, lightingFieldTexture_);
  glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
  glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
  for (GLenum axis : {GL_TEXTURE_WRAP_S, GL_TEXTURE_WRAP_T, GL_TEXTURE_WRAP_R})
    glTexParameteri(GL_TEXTURE_3D, axis, GL_CLAMP_TO_EDGE);
  glTexImage3D(GL_TEXTURE_3D, 0, GL_RG32F, dimensions_.x, dimensions_.y,
               dimensions_.z, 0, GL_RG, GL_FLOAT, lighting.data());
  glActiveTexture(GL_TEXTURE0);
  selected_ = false;
  if (glGetError() != GL_NO_ERROR)
    throw std::runtime_error("Cannot allocate CT textures");
}
void VolumeRenderer::select(const OrganVolume &v,
                            const std::vector<unsigned> *members, bool tintVolume) {
  auto mask = v.mask;
  selected_ = members && !members->empty();
  tintVolumeSelection_ = tintVolume;
  if (members)
    for (unsigned id : *members) {
      if (!mask.at(id))
        throw std::runtime_error("ROI member outside selected organ");
      mask[id] = 2;
    }
  glActiveTexture(GL_TEXTURE1);
  glBindTexture(GL_TEXTURE_3D, textures_[1]);
  glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
  glTexSubImage3D(GL_TEXTURE_3D, 0, 0, 0, 0, dimensions_.x, dimensions_.y,
                  dimensions_.z, GL_RED, GL_UNSIGNED_BYTE, mask.data());
}
void VolumeRenderer::discreteMaterials(const std::vector<unsigned> &groups,
                                      const std::vector<glm::vec4> &materials) {
  hasDiscreteMaterials_ = false;
  if (materials.empty()) return;
  GLint limit = 0;
  glGetIntegerv(GL_MAX_TEXTURE_BUFFER_SIZE, &limit);
  if (materials.size() > std::size_t(limit) ||
      groups.size() != std::size_t(dimensions_.x) * dimensions_.y * dimensions_.z ||
      std::any_of(groups.begin(), groups.end(), [&](unsigned id) { return id > materials.size(); }))
    throw std::invalid_argument("Invalid categorical material grid or table");
  if (!discreteGroups_) {
    glGenTextures(1, &discreteGroups_);
    glGenTextures(1, &discreteMaterials_);
    glGenBuffers(1, &discreteBuffer_);
  }
  glActiveTexture(GL_TEXTURE15);
  glBindTexture(GL_TEXTURE_3D, discreteGroups_);
  glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
  glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
  glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
  glTexImage3D(GL_TEXTURE_3D, 0, GL_R32UI, dimensions_.x, dimensions_.y, dimensions_.z,
               0, GL_RED_INTEGER, GL_UNSIGNED_INT, groups.data());
  glActiveTexture(GL_TEXTURE11);
  glBindTexture(GL_TEXTURE_BUFFER, discreteMaterials_);
  glBindBuffer(GL_TEXTURE_BUFFER, discreteBuffer_);
  glBufferData(GL_TEXTURE_BUFFER, materials.size() * sizeof(glm::vec4), materials.data(), GL_DYNAMIC_DRAW);
  glTexBuffer(GL_TEXTURE_BUFFER, GL_RGBA32F, discreteBuffer_);
  glActiveTexture(GL_TEXTURE0);
  hasDiscreteMaterials_ = true;
}
void VolumeRenderer::selectBranches(const std::vector<uint8_t> &mask) {
  if (!mask.empty() && mask.size() != std::size_t(branchCount_))
    throw std::invalid_argument("Branch selection does not match uploaded topology");
  GLint limit = 0;
  glGetIntegerv(GL_MAX_TEXTURE_BUFFER_SIZE, &limit);
  if (mask.size() > std::size_t(limit))
    throw std::length_error("Branch selection exceeds GPU texture-buffer capacity");
  const uint8_t zero = 0;
  glBindBuffer(GL_TEXTURE_BUFFER, branchSelectionBuffer_);
  glBufferData(GL_TEXTURE_BUFFER, std::max(std::size_t(1), mask.size()),
               mask.empty() ? &zero : mask.data(), GL_DYNAMIC_DRAW);
  glActiveTexture(GL_TEXTURE10);
  glBindTexture(GL_TEXTURE_BUFFER, branchSelectionTexture_);
  glTexBuffer(GL_TEXTURE_BUFFER, GL_R8UI, branchSelectionBuffer_);
  glActiveTexture(GL_TEXTURE0);
  if (glGetError() != GL_NO_ERROR) throw std::runtime_error("Cannot upload branch selection");
  branchSelection_ = mask;
  branchSelectionActive_ = std::any_of(mask.begin(), mask.end(), [](auto x) { return x != 0; });
  selectedBranch_ = -1;
  selected_ = false; // This original-ID selection replaces a native voxel mask.
}
void VolumeRenderer::segmentationLabels(const std::vector<uint8_t> &labels) {
  const auto count = std::size_t(dimensions_.x) * dimensions_.y * dimensions_.z;
  if (!labels.empty() && labels.size() != count)
    throw std::invalid_argument("Segmentation guide dimensions differ from CT");
  surfaceLabels_ = labels;
  surfacesUploaded_ = false;
  hasSegmentation_ = false;
  if (labels.empty()) return;
  glActiveTexture(GL_TEXTURE13);
  glBindTexture(GL_TEXTURE_3D, segmentationTexture_);
  glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
  glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
  glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
  for (GLenum axis : {GL_TEXTURE_WRAP_S, GL_TEXTURE_WRAP_T, GL_TEXTURE_WRAP_R})
    glTexParameteri(GL_TEXTURE_3D, axis, GL_CLAMP_TO_EDGE);
  glTexImage3D(GL_TEXTURE_3D, 0, GL_R8, dimensions_.x, dimensions_.y, dimensions_.z,
               0, GL_RED, GL_UNSIGNED_BYTE, labels.data());
  glActiveTexture(GL_TEXTURE0);
  if (glGetError() != GL_NO_ERROR)
    throw std::runtime_error("Cannot upload segmentation guide");
  hasSegmentation_ = true;
}

void VolumeRenderer::hybridSurfaces(const std::vector<LabelSurfaceVertex> &vertices) {
  if (!hybridSupported()) throw std::runtime_error("Hybrid PPLL requires OpenGL 4.3");
  if (!hybrid_) hybrid_ = std::make_unique<HybridSurfaceRenderer>();
  hybrid_->upload(vertices);
  surfacesUploaded_ = true;
}

void VolumeRenderer::draw(Viewport vp, const Camera &camera, float center,
                          float width, float opacity, float threshold,
                          float bandWidth, bool band, int slice, bool sublevel,
                          const VolumeRenderSettings &settings) {
  const bool hybridActive = hybridSettings_.enabled && queryMode_ == 0 && slice < 0 && hybridSupported();
  const bool multisample = glIsEnabled(GL_MULTISAMPLE);
  if (hybridActive) {
    if (!hybridShader_)
      hybridShader_ = std::make_unique<Shader>(std::string(TOPOLOGY_SHADER_DIR) + "/volume.vert",
          std::string(TOPOLOGY_SHADER_DIR) + "/volume.frag", "#version 430 core\n#define HYBRID_PPLL\n");
    if (!surfacesUploaded_)
      hybridSurfaces(surfaceLabels_.empty() ? std::vector<LabelSurfaceVertex>{} :
                     labelSurface(dimensions_, surfaceLabels_));
    hybrid_->capture(vp, camera.matrix(static_cast<float>(vp.width) / vp.height) *
                         glm::inverse(sceneToVoxel_), hybridSettings_, guide_);
  }
  glViewport(vp.x, vp.y, vp.width, vp.height);
  glEnable(GL_SCISSOR_TEST);
  glScissor(vp.x, vp.y, vp.width, vp.height);
  glDisable(GL_DEPTH_TEST);
  glDisable(GL_BLEND);
  glDisable(GL_CULL_FACE);
  const Shader &program = hybridActive ? *hybridShader_ : shader_;
  program.use();
  program.set("hybridEnabled", hybridActive);
  program.set("hybridVolume", !hybridActive || hybridSettings_.volume);
  program.set("hybridViewportOrigin", glm::vec3(vp.x, vp.y, 0));
  program.set("segmentationGuideEnabled", queryMode_ == 0 && hasSegmentation_ &&
      guide_.enabled && (slice >= 0 ? guide_.slice : guide_.volume));
  program.set("segmentationOpacity", std::clamp(guide_.opacity, 0.f, 1.f));
  for (unsigned label = 1; label < guide_.colors.size(); ++label) {
    program.set(("segmentationColors[" + std::to_string(label) + "]").c_str(), guide_.colors[label]);
    program.set(("segmentationVisible[" + std::to_string(label) + "]").c_str(), guide_.visible[label]);
  }
  program.set("topologyEnabled", topologyEnabled_);
  program.set("anatomicalContextEnabled", hasAnatomicalContext_ && contextEnabled_);
  program.set("anatomicalContextAvailable", hasAnatomicalContext_);
  program.set("anatomicalContextExtinction", std::clamp(contextExtinction_, 0.f, .1f));
  program.set("trilinearMode", trilinearTree_ != nullptr);
  program.set("separateRenderField", separateRenderField_);
  program.set("nativeUniformMaterial", nativeUniformMaterial_ && !cancellation_);
  program.set("cancellationEnabled", cancellation_ != nullptr);
  program.set("branchCount", branchCount_);
  program.set("selectedBranch", selectedBranch_);
  program.set("branchSelectionActive", branchSelectionActive_);
  program.set("queryMode", queryMode_);
  program.set("queryPosition", queryPosition_);
  program.set("pickUv", glm::vec3(pickUv_, 0));
  program.set("pickPixel", glm::vec3(pickPixel_, 0));
  program.set("inverseView", glm::inverse(camera.matrix(
                                 static_cast<float>(vp.width) / vp.height)));
  program.set("sceneToVoxel", sceneToVoxel_);
  program.set("voxelToPatient", voxelToPatient_);
  program.set("gradientToPatient",
              glm::transpose(glm::inverse(voxelToPatient_)));
  configureRendering(program, settings);
  program.set("dimensions", glm::vec3(dimensions_));
  program.set("windowCenter", center);
  program.set("windowWidth", width);
  program.set("opacity", opacity);
  program.set("threshold", threshold);
  program.set("bandWidth", bandWidth);
  program.set("showBand", band);
  program.set("hasSelection", selected_);
  program.set("hasDiscreteMaterials", hasDiscreteMaterials_ && !topologyEnabled_);
  program.set("tintVolumeSelection", tintVolumeSelection_);
  program.set("slice", slice);
  program.set("referenceSlice", settings.referenceSlice);
  program.set("sublevelOnly", sublevel);
  program.set("aspectCorrection",
              static_cast<float>(vp.width) / vp.height / sliceAspect_);
  bindTextures(program);
  glBindVertexArray(vao_);
  glDrawArrays(GL_TRIANGLES, 0, 3);
  if (hybridActive) {
    glMemoryBarrier(GL_SHADER_STORAGE_BARRIER_BIT | GL_BUFFER_UPDATE_BARRIER_BIT);
    if (multisample) glEnable(GL_MULTISAMPLE);
  }
  glBindVertexArray(0);
  glActiveTexture(GL_TEXTURE0);
  glDisable(GL_SCISSOR_TEST);
}

void VolumeRenderer::configureRendering(const Shader &program, const VolumeRenderSettings &settings) {
  program.set("shading", settings.shading);
  program.set("jitter", settings.jitter);
  program.set("nodeHighlight", settings.nodeHighlight);
  program.set("hasNodeTransfer", hasNodeTransfer_);
  program.set("smoothMask", settings.smoothMask);
  program.set("contextOpacity", std::clamp(settings.contextOpacity, 0.f, 1.f));
  program.set("desaturateContext", settings.desaturateContext && settings.contextOpacity < 1.f);
  program.set("coloredOnly", settings.coloredOnly);
  program.set("sliceAnalysisField", settings.sliceAnalysisField);
  program.set("revealFocus", settings.revealFocus);
  program.set("focusAtMaskEntry", settings.focusAtMaskEntry && !topologyEnabled_);
  program.set("focusTransmittance",
              std::clamp(settings.focusTransmittance, 0.05f, 0.95f));
  program.set("shadows",
              settings.shadows && settings.shading && queryMode_ == 0);
  program.set("shadowDistanceMm",
              std::clamp(settings.shadowDistanceMm, 1.f, 100.f));
  program.set("shadowStrength", std::clamp(settings.shadowStrength, 0.f, 1.f));
  program.set("ambient", std::clamp(settings.ambient, 0.1f, 1.f));
  program.set("smoothNormals", settings.smoothNormals);
  program.set("normalRadiusMm",
              std::clamp(settings.normalRadiusMm, 0.25f, 5.f));
  program.set("ambientOcclusion",
              settings.ambientOcclusion && settings.shading && queryMode_ == 0);
  program.set("aoDistanceMm", std::clamp(settings.aoDistanceMm, 0.5f, 20.f));
  program.set("aoStrength", std::clamp(settings.aoStrength, 0.f, 1.f));
  program.set("linearCompositing", settings.linearCompositing);
  program.set("sampleStepMm",
              minimumSpacing_ * std::clamp(settings.stepVoxels, 0.1f, 1.f));
}

void VolumeRenderer::bindTextures(const Shader &program) {
  bindTexture(program, "discreteGroups", 15, GL_TEXTURE_3D, discreteGroups_);
  bindTexture(program, "discreteMaterials", 11, GL_TEXTURE_BUFFER, discreteMaterials_);
  bindTexture(program, "cancellationRecords", 6, GL_TEXTURE_BUFFER, cancellationTexture_);
  bindTexture(program, "branchSelection", 10, GL_TEXTURE_BUFFER, branchSelectionTexture_);
  bindTexture(program, "segmentationTexture", 13, GL_TEXTURE_3D, segmentationTexture_);
  bindTexture(program, "anatomicalContextTexture", 12, GL_TEXTURE_3D, anatomicalContextTexture_);
  bindTexture(program, "densityTexture", 0, GL_TEXTURE_3D, textures_[0]);
  bindTexture(program, "maskTexture", 1, GL_TEXTURE_3D, textures_[1]);
  bindTexture(program, "scalarTexture", 2, GL_TEXTURE_3D, textures_[2]);
  bindTexture(program, "transferTexture", 3, GL_TEXTURE_1D, transferTexture_);
  bindTexture(program, "nodeTransferTexture", 14, GL_TEXTURE_1D,
              hasNodeTransfer_ ? nodeTransferTexture_ : transferTexture_);
  bindTexture(program, "coverageTexture", 4, GL_TEXTURE_3D, coverageTexture_);
  bindTexture(program, "centerVertices", 5, GL_TEXTURE_3D, topologyTextures_[0]);
  bindTexture(program, "branchRecords", 7, GL_TEXTURE_BUFFER, topologyTextures_[1]);
  bindTexture(program, "branchTables", 8, GL_TEXTURE_BUFFER, topologyTextures_[2]);
  bindTexture(program, "lightingFieldTexture", 9, GL_TEXTURE_3D,
              lightingFieldTexture_);
  bindTexture(program, "renderTexture", 16, GL_TEXTURE_3D, renderTexture_);
}

void VolumeRenderer::uploadBranchTransfer(const ContourBranches &b, const BranchTransfer &tf,
    const std::function<glm::vec3(unsigned)> &heightBounds) {
  std::vector<int> rows(b.branches.size(), -1);
  std::vector<glm::vec4> tables;
  for (unsigned i = 0; i < b.branches.size(); ++i)
    if (tf.overrides[i]) {
      // Header immediately before each LUT: pinned scalar domain or shared
      // domain flag. IDs/row offsets still use discrete buffer fetches.
      const auto domain = tf.overrides[i]->scalarDomain(0, 1);
      tables.emplace_back(domain.center, domain.width, tf.overrides[i]->domain ? 1 : 0, 0);
      if (tables.size() >= (1u << 24))
        throw std::length_error("Local TF row offsets exceed exact GPU float storage");
      rows[i] = static_cast<int>(tables.size());
      const auto table = tf.overrides[i]->table();
      tables.insert(tables.end(), table.begin(), table.end());
    }
  if (tables.empty())
    tables.emplace_back(0);
  std::vector<glm::vec4> records;
  for (unsigned i = 0; i < b.branches.size(); ++i) {
    const auto &branch = b.branches[i];
    const auto bounds = heightBounds(branch.saddle);
    records.emplace_back(branch.parent, branch.depth,
                          bounds.z,
                         tf.representative[i]);
    const int source = tf.source(i, b);
    records.emplace_back(source < 0 ? -1 : rows[source], bounds.x, bounds.y,
                         b.nodeBranch.at(branch.saddle));
  }
  GLint limit = 0;
  glGetIntegerv(GL_MAX_TEXTURE_BUFFER_SIZE, &limit);
  nativeUniformMaterial_ = !records.empty();
  for (std::size_t i = 1; i < b.branches.size(); ++i)
    nativeUniformMaterial_ &= records[2*i + 1].x == records[1].x;
  for (int i = 0; i < 2; ++i) {
    const auto &data = i == 0 ? records : tables;
    if (data.size() > static_cast<size_t>(limit))
      throw std::runtime_error("Contour transfer data exceeds GPU buffer size");
    glBindBuffer(GL_TEXTURE_BUFFER, topologyBuffers_[i]);
    glBufferData(GL_TEXTURE_BUFFER, data.size() * sizeof(glm::vec4),
                 data.data(), GL_STATIC_DRAW);
    glActiveTexture(GL_TEXTURE7 + i);
    glBindTexture(GL_TEXTURE_BUFFER, topologyTextures_[i + 1]);
    glTexBuffer(GL_TEXTURE_BUFFER, GL_RGBA32F, topologyBuffers_[i]);
  }
  glActiveTexture(GL_TEXTURE0);
}

glm::vec4 VolumeRenderer::query(const Camera &camera, float center, float width,
                                float opacity, int slice,
                                const VolumeRenderSettings &settings,
                                Viewport viewport) {
  GLint previous = 0, previousRead = 0, oldViewport[4], oldScissor[4];
  const bool scissorEnabled = glIsEnabled(GL_SCISSOR_TEST);
  glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &previous);
  glGetIntegerv(GL_READ_FRAMEBUFFER_BINDING, &previousRead);
  glGetIntegerv(GL_VIEWPORT, oldViewport);
  glGetIntegerv(GL_SCISSOR_BOX, oldScissor);
  GLuint fbo = 0, texture = 0;
  glGenFramebuffers(1, &fbo);
  glGenTextures(1, &texture);
  glBindTexture(GL_TEXTURE_2D, texture);
  glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA32F, 1, 1, 0, GL_RGBA, GL_FLOAT,
               nullptr);
  glBindFramebuffer(GL_FRAMEBUFFER, fbo);
  glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D,
                         texture, 0);
  // Preserve the source viewport's aspect ratio while drawing only its query
  // pixel.
  draw(viewport, camera, center, width, opacity, queryThreshold_,
       queryBandWidth_, queryBand_, slice, false, settings);
  glm::vec4 result(0);
  glReadPixels(0, 0, 1, 1, GL_RGBA, GL_FLOAT, &result.x);
  glBindFramebuffer(GL_DRAW_FRAMEBUFFER, previous);
  glBindFramebuffer(GL_READ_FRAMEBUFFER, previousRead);
  glDeleteFramebuffers(1, &fbo);
  glDeleteTextures(1, &texture);
  glViewport(oldViewport[0], oldViewport[1], oldViewport[2], oldViewport[3]);
  glScissor(oldScissor[0], oldScissor[1], oldScissor[2], oldScissor[3]);
  if (scissorEnabled)
    glEnable(GL_SCISSOR_TEST);
  queryMode_ = 0;
  return result;
}
glm::vec2 VolumeRenderer::classifyGpu(glm::vec3 position) {
  queryMode_ = 2;
  queryPosition_ = position;
  const auto result = query(Camera{}, 0, 1, 1, -1, {}, {0, 0, 1, 1});
  return {result.x - 1, result.y};
}
glm::vec2 VolumeRenderer::classify(glm::vec3 position) {
  const auto gpu = classifyGpu(position);
  if (gpu.x != -2 || !trilinearTree_) return gpu;
  const auto sample = trilinearProductionSample(*trilinearTree_, glm::dvec3(position));
  return {sample.region.kind == ContourRegion::Kind::Outside ? -1.f :
      float(trilinearExploration_->hierarchy.owner(sample.region)), sample.value.convert_to<float>()};
}
glm::vec4 VolumeRenderer::materialGpu(glm::vec3 position, float center, float width) {
  queryMode_ = 4;
  queryPosition_ = position;
  queryBand_ = false;
  return query(Camera{}, center, width, 1, -1, {}, {0, 0, 1, 1});
}
int VolumeRenderer::pick(glm::vec2 uv, Viewport vp, const Camera &camera,
                         float center, float width, float opacity, int slice,
                         const VolumeRenderSettings &settings, float threshold,
                         float bandWidth, bool band) {
  if (!topologyEnabled_)
    return -1;
  if (vp.width <= 0 || vp.height <= 0)
    return -1;
  prepareRayQuery(uv, vp, 1);
  queryThreshold_ = threshold;
  queryBandWidth_ = bandWidth;
  queryBand_ = band;
  vp.x = vp.y = 0;
  const int result = int(query(camera, center, width, opacity, slice, settings, vp).x) - 1;
  return result == -2 && trilinearTree_ ?
      cpuTrilinearPick(pickUv_, vp, camera, center, width, opacity, slice, settings) : result;
}
glm::vec4 VolumeRenderer::visibility(glm::vec2 uv, Viewport vp,
                                     const Camera &camera, float center,
                                     float width, float opacity,
                                     const VolumeRenderSettings &settings) {
  const bool hasFocus = selected_ || (topologyEnabled_ && (selectedBranch_ >= 0 || branchSelectionActive_));
  if (!hasFocus || vp.width <= 0 || vp.height <= 0)
    return {-1, 0, 1, 0};
  prepareRayQuery(uv, vp, 3);
  vp.x = vp.y = 0;
  const auto result = query(camera, center, width, opacity, -1, settings, vp);
  if (result.x != -2 || !trilinearTree_) return result;
  const auto cpu = cpuTrilinearRay(pickUv_, vp, camera, center, width, opacity, settings);
  return {float(cpu.firstFocusTransmittance), float(cpu.premultiplied.a),
      float(cpu.foregroundScale), cpu.firstFocusTransmittance >= 0 ? 1.f : 0.f};
}

void VolumeRenderer::prepareRayQuery(glm::vec2 uv, Viewport viewport, int mode) {
  queryMode_ = mode;
  const glm::vec2 size(viewport.width, viewport.height);
  const auto pixel =
      glm::clamp(glm::floor(uv * size), glm::vec2(0), size - 1.f) + .5f;
  pickUv_ = pixel / size;
  pickPixel_ = glm::vec2(viewport.x, viewport.y) + pixel;
  queryThreshold_ = queryBandWidth_ = 0;
  queryBand_ = false;
}
} // namespace topology
