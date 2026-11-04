#pragma once
#include "topology/graphics/Gl.hpp"
#include <glm/glm.hpp>
#include <vector>

namespace topology {

struct RenderVertex {
  glm::vec3 position;
  glm::vec3 normal{0, 0, 1};
  glm::vec3 color{1};
};

// Owns VAO/VBO/EBO. Destruction must happen while the OpenGL context is alive.
class Buffer {
public:
  Buffer();
  ~Buffer();
  Buffer(const Buffer &) = delete;
  Buffer &operator=(const Buffer &) = delete;
  void upload(const std::vector<RenderVertex> &vertices,
              const std::vector<unsigned> &indices = {});
  void draw(GLenum primitive) const;

private:
  GLuint vao_ = 0, vbo_ = 0, ebo_ = 0;
  GLsizei count_ = 0;
  bool indexed_ = false;
  GLsizeiptr vertexCapacity_ = 0, indexCapacity_ = 0;
};

} // namespace topology
