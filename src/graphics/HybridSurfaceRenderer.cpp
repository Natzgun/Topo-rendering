#include "topology/graphics/HybridSurfaceRenderer.hpp"
#include <algorithm>
#include <cstddef>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace topology {
bool HybridSurfaceRenderer::supported() {
  GLint major = 0, minor = 0;
  glGetIntegerv(GL_MAJOR_VERSION, &major);
  glGetIntegerv(GL_MINOR_VERSION, &minor);
  return major > 4 || (major == 4 && minor >= 3);
}
HybridSurfaceRenderer::HybridSurfaceRenderer()
    : shader_(std::string(TOPOLOGY_SHADER_DIR) + "/hybrid_capture.vert",
              std::string(TOPOLOGY_SHADER_DIR) + "/hybrid_capture.frag") {
  glGenVertexArrays(1, &vao_);
  glGenBuffers(1, &vertices_);
  glGenTextures(1, &heads_);
  glGenBuffers(1, &nodes_);
  glGenBuffers(1, &counters_);
  glGenFramebuffers(1, &clearFbo_);
  glBindBuffer(GL_SHADER_STORAGE_BUFFER, counters_);
  const HybridStats zero{};
  glBufferData(GL_SHADER_STORAGE_BUFFER, sizeof(zero), &zero, GL_DYNAMIC_READ);
  glBindVertexArray(vao_);
  glBindBuffer(GL_ARRAY_BUFFER, vertices_);
  glEnableVertexAttribArray(0);
  glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, sizeof(LabelSurfaceVertex), nullptr);
  glEnableVertexAttribArray(1);
  glVertexAttribIPointer(1, 1, GL_UNSIGNED_INT, sizeof(LabelSurfaceVertex),
      reinterpret_cast<void *>(offsetof(LabelSurfaceVertex, label)));
  glBindVertexArray(0);
}
HybridSurfaceRenderer::~HybridSurfaceRenderer() {
  glDeleteVertexArrays(1, &vao_);
  glDeleteBuffers(1, &vertices_);
  glDeleteTextures(1, &heads_);
  glDeleteBuffers(1, &nodes_);
  glDeleteBuffers(1, &counters_);
  glDeleteFramebuffers(1, &clearFbo_);
}
void HybridSurfaceRenderer::upload(const std::vector<LabelSurfaceVertex> &vertices) {
  if (vertices.size() % 3 || vertices.size() > std::numeric_limits<GLsizei>::max())
    throw std::invalid_argument("Hybrid surface must contain complete triangles");
  for (const auto &vertex : vertices) {
    if (vertex.label == 0 || vertex.label > 6 ||
        !std::isfinite(vertex.position.x) || !std::isfinite(vertex.position.y) ||
        !std::isfinite(vertex.position.z))
      throw std::invalid_argument("Invalid hybrid surface vertex");
  }
  vertexCount_ = 0;
  glBindBuffer(GL_ARRAY_BUFFER, vertices_);
  glBufferData(GL_ARRAY_BUFFER, vertices.size()*sizeof(LabelSurfaceVertex),
               vertices.data(), GL_STATIC_DRAW);
  if (glGetError() != GL_NO_ERROR)
    throw std::runtime_error("Cannot allocate hybrid surface geometry");
  vertexCount_ = static_cast<GLsizei>(vertices.size());
}
void HybridSurfaceRenderer::resize(int width, int height, unsigned memoryMiB) {
  GLint64 limit = 0;
  glGetInteger64v(GL_MAX_SHADER_STORAGE_BLOCK_SIZE, &limit);
  // std430 node: vec4 material, float depth, uint next, uint label, uint pad.
  const auto bytes = std::min<std::uint64_t>(std::uint64_t(std::clamp(memoryMiB, 1u, 1024u))*1024*1024,
                                           static_cast<std::uint64_t>(limit));
  const unsigned capacity = static_cast<unsigned>(bytes / 32);
  if (width == width_ && height == height_ && capacity == capacity_) return;
  width_ = height_ = 0;
  glBindTexture(GL_TEXTURE_2D, heads_);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
  glTexImage2D(GL_TEXTURE_2D, 0, GL_R32UI, width, height, 0, GL_RED_INTEGER, GL_UNSIGNED_INT, nullptr);
  glBindBuffer(GL_SHADER_STORAGE_BUFFER, nodes_);
  glBufferData(GL_SHADER_STORAGE_BUFFER, capacity*std::size_t(32), nullptr, GL_DYNAMIC_DRAW);
  if (glGetError() != GL_NO_ERROR)
    throw std::runtime_error("Cannot allocate hybrid buffers; lower the node budget or viewport size");
  width_ = width;
  height_ = height;
  capacity_ = capacity;
}
void HybridSurfaceRenderer::bind() const {
  glBindImageTexture(0, heads_, 0, GL_FALSE, 0, GL_READ_WRITE, GL_R32UI);
  glBindBufferBase(GL_SHADER_STORAGE_BUFFER, 0, nodes_);
  glBindBufferBase(GL_SHADER_STORAGE_BUFFER, 1, counters_);
}
void HybridSurfaceRenderer::capture(Viewport vp, const glm::mat4 &matrix,
    const HybridSettings &settings, const SegmentationGuide &materials) {
  if (vp.width <= 0 || vp.height <= 0)
    throw std::invalid_argument("Hybrid viewport must have positive dimensions");
  resize(vp.width, vp.height, settings.memoryMiB);
  GLint framebuffer = 0;
  glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &framebuffer);
  glBindFramebuffer(GL_DRAW_FRAMEBUFFER, clearFbo_);
  glMemoryBarrier(GL_FRAMEBUFFER_BARRIER_BIT);
  glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, heads_, 0);
  if (glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER) != GL_FRAMEBUFFER_COMPLETE) {
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, framebuffer);
    throw std::runtime_error("Cannot clear hybrid head pointers");
  }
  glDisable(GL_SCISSOR_TEST);
  glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
  const GLuint empty[4]{~0u, ~0u, ~0u, ~0u};
  glClearBufferuiv(GL_COLOR, 0, empty);
  glBindFramebuffer(GL_DRAW_FRAMEBUFFER, framebuffer);
  const HybridStats zero{};
  glBindBuffer(GL_SHADER_STORAGE_BUFFER, counters_);
  glBufferSubData(GL_SHADER_STORAGE_BUFFER, 0, sizeof(zero), &zero);
  bind();
  glViewport(vp.x, vp.y, vp.width, vp.height);
  glEnable(GL_SCISSOR_TEST);
  glScissor(vp.x, vp.y, vp.width, vp.height);
  glDisable(GL_DEPTH_TEST);
  glDisable(GL_CULL_FACE);
  glDisable(GL_BLEND);
  // PPLL addresses pixels, not MSAA samples. Resolve and capture use the same grid.
  glDisable(GL_MULTISAMPLE);
  glColorMask(GL_FALSE, GL_FALSE, GL_FALSE, GL_FALSE);
  shader_.use();
  shader_.set("voxelToClip", matrix);
  shader_.set("viewportOrigin", glm::vec3(vp.x, vp.y, 0));
  shader_.set("nodeCapacity", static_cast<int>(capacity_));
  shader_.set("surfaceOpacity", std::clamp(settings.opacity, 0.f, 1.f));
  for (unsigned i = 1; i < materials.colors.size(); ++i) {
    shader_.set(("surfaceColors[" + std::to_string(i) + "]").c_str(), materials.colors[i]);
    shader_.set(("surfaceVisible[" + std::to_string(i) + "]").c_str(), materials.visible[i]);
  }
  glBindVertexArray(vao_);
  if (settings.surfaces) glDrawArrays(GL_TRIANGLES, 0, vertexCount_);
  glBindVertexArray(0);
  glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
  glMemoryBarrier(GL_SHADER_STORAGE_BARRIER_BIT | GL_SHADER_IMAGE_ACCESS_BARRIER_BIT);
}
HybridStats HybridSurfaceRenderer::stats() const {
  HybridStats result;
  glMemoryBarrier(GL_BUFFER_UPDATE_BARRIER_BIT);
  glBindBuffer(GL_SHADER_STORAGE_BUFFER, counters_);
  glGetBufferSubData(GL_SHADER_STORAGE_BUFFER, 0, sizeof(result), &result);
  return result;
}
} // namespace topology
