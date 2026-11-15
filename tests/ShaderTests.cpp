#include "topology/graphics/Shader.hpp"
#include <iostream>
#include <map>
#include <stdexcept>
#include <utility>

namespace {
std::map<std::pair<GLuint, std::string>, unsigned> lookups;
GLuint nextProgram = 0;
GLint lastLocation = 0;
unsigned updates = 0;
void require(bool condition, const char *message) {
  if (!condition) throw std::runtime_error(message);
}
void updated(GLint location) {
  lastLocation = location;
  ++updates;
}
}

// Exercise the real Shader implementation without a driver or display.
extern "C" {
GLuint glCreateShader(GLenum) { return 1; }
void glShaderSource(GLuint, GLsizei, const GLchar *const *, const GLint *) {}
void glCompileShader(GLuint) {}
void glGetShaderiv(GLuint, GLenum, GLint *value) { *value = GL_TRUE; }
void glGetShaderInfoLog(GLuint, GLsizei, GLsizei *, GLchar *) {}
void glDeleteShader(GLuint) {}
GLuint glCreateProgram() { return ++nextProgram; }
void glAttachShader(GLuint, GLuint) {}
void glLinkProgram(GLuint) {}
void glGetProgramiv(GLuint, GLenum, GLint *value) { *value = GL_TRUE; }
void glGetProgramInfoLog(GLuint, GLsizei, GLsizei *, GLchar *) {}
void glDeleteProgram(GLuint) {}
void glUseProgram(GLuint) {}
GLint glGetUniformLocation(GLuint program, const GLchar *name) {
  ++lookups[{program, name}];
  return std::string(name) == "missing" ? -1 : GLint(program * 100);
}
void glUniformMatrix4fv(GLint location, GLsizei count, GLboolean transpose, const GLfloat *value) {
  require(count == 1 && transpose == GL_FALSE && value[0] == 2.f,
          "Matrix uniform changed");
  updated(location);
}
void glUniform1f(GLint location, GLfloat value) {
  require(value == .5f, "Float uniform changed");
  updated(location);
}
void glUniform1i(GLint location, GLint value) {
  require(value == 1 || value == 7, "Integer/bool uniform changed");
  updated(location);
}
void glUniform3fv(GLint location, GLsizei count, const GLfloat *value) {
  require(count == 1 && value[0] == 1 && value[1] == 2 && value[2] == 3,
          "Vector uniform changed");
  updated(location);
}
}

int main() {
  try {
    const std::string vertex = std::string(TOPOLOGY_SHADER_DIR) + "/volume.vert";
    const std::string fragment = std::string(TOPOLOGY_SHADER_DIR) + "/volume.frag";
    const topology::Shader shader(vertex, fragment);
    for (unsigned i = 0; i < 20; ++i) {
      shader.set("matrix", glm::mat4(2.f));
      shader.set("float", .5f);
      shader.set("bool", true);
      shader.set("int", 7);
      shader.set("vector", glm::vec3(1, 2, 3));
    }
    require(updates == 100 && lookups.size() == 5,
            "Caching must not skip uniform updates");
    for (const auto &entry : lookups)
      require(entry.second == 1, "Uniform location was queried repeatedly");
    shader.set("missing", 7);
    shader.set("missing", 7);
    require(lookups.at({1, "missing"}) == 1 && lastLocation == -1,
            "Inactive uniform locations must also be cached");
    std::string name = "first";
    shader.set(name.c_str(), 7);
    name = "other";
    shader.set(name.c_str(), 7);
    name = "first";
    shader.set(name.c_str(), 7);
    require(lookups.at({1, "first"}) == 1 && lookups.at({1, "other"}) == 1,
            "Cache keys must own uniform names");
    const topology::Shader second(vertex, fragment);
    second.set("int", 7);
    require(lookups.at({2, "int"}) == 1 && lastLocation == 200,
            "Uniform locations must be isolated per program");
    std::cout << "PASS per-program uniform cache, inactive locations and all setters\n";
  } catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
