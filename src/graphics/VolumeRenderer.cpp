#include "topology/graphics/VolumeRenderer.hpp"
#include <glm/gtc/matrix_transform.hpp>
#include <algorithm>
#include <stdexcept>

namespace topology {
VolumeRenderer::VolumeRenderer()
    : shader_(std::string(TOPOLOGY_SHADER_DIR) + "/volume.vert",
              std::string(TOPOLOGY_SHADER_DIR) + "/volume.frag") {
  glGenVertexArrays(1, &vao_);
  glGenTextures(3, textures_);
  glGenTextures(1, &transferTexture_);
  glGenTextures(1, &coverageTexture_);
  transferFunction(TransferFunction{});
}
VolumeRenderer::~VolumeRenderer() {
  glDeleteTextures(3, textures_);
  glDeleteTextures(1, &transferTexture_);
  glDeleteTextures(1, &coverageTexture_);
  glDeleteVertexArrays(1, &vao_);
}
void VolumeRenderer::transferFunction(const TransferFunction &transfer) {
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
void VolumeRenderer::upload(const OrganVolume &volume) {
  dimensions_ = volume.dimensions;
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
                                                  : volume.scalar.data()));
  }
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
  glActiveTexture(GL_TEXTURE0);
  selected_ = false;
  if (glGetError() != GL_NO_ERROR)
    throw std::runtime_error("Cannot allocate CT textures");
}
void VolumeRenderer::select(const OrganVolume &v,
                            const std::vector<unsigned> *members) {
  auto mask = v.mask;
  selected_ = members && !members->empty();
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
void VolumeRenderer::draw(Viewport vp, const Camera &camera, float center,
                          float width, float opacity, float threshold,
                          float bandWidth, bool band, int slice, bool sublevel,
                          const VolumeRenderSettings &settings) {
  glViewport(vp.x, vp.y, vp.width, vp.height);
  glEnable(GL_SCISSOR_TEST);
  glScissor(vp.x, vp.y, vp.width, vp.height);
  glDisable(GL_DEPTH_TEST);
  glDisable(GL_BLEND);
  glDisable(GL_CULL_FACE);
  shader_.use();
  shader_.set("inverseView", glm::inverse(camera.matrix(
                                 static_cast<float>(vp.width) / vp.height)));
  shader_.set("sceneToVoxel", sceneToVoxel_);
  shader_.set("voxelToPatient", voxelToPatient_);
  shader_.set("gradientToPatient",
              glm::transpose(glm::inverse(voxelToPatient_)));
  shader_.set("shading", settings.shading);
  shader_.set("jitter", settings.jitter);
  shader_.set("smoothMask", settings.smoothMask);
  shader_.set("sampleStepMm",
              minimumSpacing_ * std::clamp(settings.stepVoxels, 0.1f, 1.f));
  shader_.set("dimensions", glm::vec3(dimensions_));
  shader_.set("windowCenter", center);
  shader_.set("windowWidth", width);
  shader_.set("opacity", opacity);
  shader_.set("threshold", threshold);
  shader_.set("bandWidth", bandWidth);
  shader_.set("showBand", band);
  shader_.set("hasSelection", selected_);
  shader_.set("slice", slice);
  shader_.set("sublevelOnly", sublevel);
  shader_.set("aspectCorrection",
              static_cast<float>(vp.width) / vp.height / sliceAspect_);
  for (int i = 0; i < 3; ++i) {
    glActiveTexture(GL_TEXTURE0 + i);
    glBindTexture(GL_TEXTURE_3D, textures_[i]);
  }
  shader_.set("densityTexture", 0);
  shader_.set("maskTexture", 1);
  shader_.set("scalarTexture", 2);
  glActiveTexture(GL_TEXTURE3);
  glBindTexture(GL_TEXTURE_1D, transferTexture_);
  shader_.set("transferTexture", 3);
  glActiveTexture(GL_TEXTURE4);
  glBindTexture(GL_TEXTURE_3D, coverageTexture_);
  shader_.set("coverageTexture", 4);
  glBindVertexArray(vao_);
  glDrawArrays(GL_TRIANGLES, 0, 3);
  glBindVertexArray(0);
  glActiveTexture(GL_TEXTURE0);
  glDisable(GL_SCISSOR_TEST);
}
} // namespace topology
