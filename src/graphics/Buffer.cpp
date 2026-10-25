#include "topology/graphics/Buffer.hpp"
#include <cstddef>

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
  glBindVertexArray(vao_);
  glBindBuffer(GL_ARRAY_BUFFER, vbo_);
  glBufferData(GL_ARRAY_BUFFER,
               static_cast<GLsizeiptr>(vertices.size() * sizeof(RenderVertex)),
               vertices.data(), GL_DYNAMIC_DRAW);
  indexed_ = !indices.empty();
  count_ = static_cast<GLsizei>(indexed_ ? indices.size() : vertices.size());
  if (indexed_) {
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, ebo_);
    glBufferData(GL_ELEMENT_ARRAY_BUFFER,
                 static_cast<GLsizeiptr>(indices.size() * sizeof(unsigned)),
                 indices.data(), GL_DYNAMIC_DRAW);
  }
  glBindVertexArray(0);
}

void Buffer::draw(GLenum primitive) const {
  glBindVertexArray(vao_);
  if (indexed_)
    glDrawElements(primitive, count_, GL_UNSIGNED_INT, nullptr);
  else
    glDrawArrays(primitive, 0, count_);
  glBindVertexArray(0);
}
} // namespace topology
