#pragma once
#include "topology/graphics/Gl.hpp"
#include <glm/glm.hpp>
#include <string>

namespace topology {

class Shader {
public:
  // Optional replacement for the first #version line, including feature defines.
  Shader(const std::string &vertexPath, const std::string &fragmentPath,
         const std::string &header = {});
  ~Shader();
  Shader(const Shader &) = delete;
  Shader &operator=(const Shader &) = delete;
  void use() const;
  void set(const char *name, const glm::mat4 &value) const;
  void set(const char *name, float value) const;
  void set(const char *name, bool value) const;
  void set(const char *name, int value) const;
  void set(const char *name, const glm::vec3 &value) const;

private:
  GLuint program_ = 0;
};

} // namespace topology
