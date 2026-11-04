#include "topology/graphics/Buffer.hpp"
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>

namespace topology {

Buffer::Buffer() {
  glGenVertexArrays(1, &vao_);
  glGenBuffers(1, &vbo_);
  glGenBuffers(1, &ebo_);
  glBindVertexArray(vao_);
  glBindBuffer(GL_ARRAY_BUFFER, vbo_);
  glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, ebo_);
  glEnableVertexAttribArray(0);
  glVertexAttribPointer(
      0, 3, GL_FLOAT, GL_FALSE, sizeof(RenderVertex),
      reinterpret_cast<void *>(offsetof(RenderVertex, position)));
  glEnableVertexAttribArray(1);
  glVertexAttribPointer(
      1, 3, GL_FLOAT, GL_FALSE, sizeof(RenderVertex),
      reinterpret_cast<void *>(offsetof(RenderVertex, normal)));
  glEnableVertexAttribArray(2);
  glVertexAttribPointer(
      2, 3, GL_FLOAT, GL_FALSE, sizeof(RenderVertex),
      reinterpret_cast<void *>(offsetof(RenderVertex, color)));
  glBindVertexArray(0);
}

Buffer::~Buffer() {
  glDeleteBuffers(1, &ebo_);
  glDeleteBuffers(1, &vbo_);
  glDeleteVertexArrays(1, &vao_);
}

void Buffer::upload(const std::vector<RenderVertex> &vertices,
                    const std::vector<unsigned> &indices) {
  count_ = 0;
  indexed_ = false;
  const auto count = indices.empty() ? vertices.size() : indices.size();
  if (count > std::size_t(std::numeric_limits<GLsizei>::max()) ||
      vertices.size() > std::size_t(std::numeric_limits<GLsizeiptr>::max()) / sizeof(RenderVertex) ||
      indices.size() > std::size_t(std::numeric_limits<GLsizeiptr>::max()) / sizeof(unsigned))
    throw std::length_error("Geometry exceeds OpenGL draw/storage limits");
  for (auto index : indices)
    if (index >= vertices.size()) throw std::invalid_argument("Geometry index exceeds vertex storage");
  const auto upload = [](GLenum target, GLsizeiptr bytes, const void *data, GLsizeiptr &capacity) {
    if (bytes > capacity) {
      glBufferData(target, bytes, nullptr, GL_DYNAMIC_DRAW);
      if (glGetError() != GL_NO_ERROR)
        throw std::runtime_error("Cannot allocate geometry buffer (" + std::to_string(bytes) + " bytes)");
      capacity = bytes;
    }
    if (bytes) {
      // Reuse storage: orphaning a new allocation for every graph batch can retain
      // gigabytes of in-flight buffers even when each individual batch is small.
      glBufferSubData(target, 0, bytes, data);
      if (glGetError() != GL_NO_ERROR) throw std::runtime_error("Cannot upload geometry buffer");
    }
  };
  glBindVertexArray(vao_);
  try {
    glBindBuffer(GL_ARRAY_BUFFER, vbo_);
    upload(GL_ARRAY_BUFFER, vertices.size() * sizeof(RenderVertex), vertices.data(), vertexCapacity_);
    if (!indices.empty()) {
      glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, ebo_);
      upload(GL_ELEMENT_ARRAY_BUFFER, indices.size() * sizeof(unsigned), indices.data(), indexCapacity_);
    }
  } catch (...) {
    glBindVertexArray(0);
    throw; // count_ remains zero: a failed upload must never issue an unsafe draw.
  }
  count_ = static_cast<GLsizei>(count);
  indexed_ = !indices.empty();
  glBindVertexArray(0);
}

void Buffer::draw(GLenum primitive) const {
  if (!count_) return;
  glBindVertexArray(vao_);
  if (indexed_)
    glDrawElements(primitive, count_, GL_UNSIGNED_INT, nullptr);
  else
    glDrawArrays(primitive, 0, count_);
  glBindVertexArray(0);
}
} // namespace topology
