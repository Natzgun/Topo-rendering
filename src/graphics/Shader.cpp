#include "topology/graphics/Shader.hpp"
#include <glm/gtc/type_ptr.hpp>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace topology {
namespace {
GLuint compile(GLenum stage, const std::string &path, const std::string &header) {
  std::ifstream input(path);
  if (!input)
    throw std::runtime_error("Cannot open shader: " + path);
  std::ostringstream contents;
  contents << input.rdbuf();
  std::string source = contents.str();
  if (!header.empty()) source = header + source.substr(source.find('\n') + 1);
  const char *text = source.c_str();
  const GLuint shader = glCreateShader(stage);
  glShaderSource(shader, 1, &text, nullptr);
  glCompileShader(shader);
  GLint success = 0;
  glGetShaderiv(shader, GL_COMPILE_STATUS, &success);
  if (!success) {
    GLint length = 0;
    glGetShaderiv(shader, GL_INFO_LOG_LENGTH, &length);
    std::vector<char> log(static_cast<std::size_t>(length) + 1);
    glGetShaderInfoLog(shader, length, nullptr, log.data());
    glDeleteShader(shader);
    throw std::runtime_error(path + ": " + log.data());
  }
  return shader;
}
} // namespace

Shader::Shader(const std::string &vertexPath, const std::string &fragmentPath,
               const std::string &header) {
  const GLuint vertex = compile(GL_VERTEX_SHADER, vertexPath, header);
  GLuint fragment = 0;
  try {
    fragment = compile(GL_FRAGMENT_SHADER, fragmentPath, header);
  } catch (...) {
    glDeleteShader(vertex);
    throw;
  }
  program_ = glCreateProgram();
  glAttachShader(program_, vertex);
  glAttachShader(program_, fragment);
  glLinkProgram(program_);
  glDeleteShader(vertex);
  glDeleteShader(fragment);
  GLint success = 0;
  glGetProgramiv(program_, GL_LINK_STATUS, &success);
  if (!success) {
    GLint length = 0;
    glGetProgramiv(program_, GL_INFO_LOG_LENGTH, &length);
    std::vector<char> log(static_cast<std::size_t>(length) + 1);
    glGetProgramInfoLog(program_, length, nullptr, log.data());
    glDeleteProgram(program_);
    program_ = 0;
    throw std::runtime_error(std::string("Shader link failed: ") + log.data());
  }
}

Shader::~Shader() { glDeleteProgram(program_); }
void Shader::use() const { glUseProgram(program_); }
GLint Shader::location(const char *name) const {
  const auto found = locations_.find(name);
  if (found != locations_.end())
    return found->second;
  const GLint value = glGetUniformLocation(program_, name);
  locations_.emplace(name, value);
  return value;
}
void Shader::set(const char *name, const glm::mat4 &value) const {
  glUniformMatrix4fv(location(name), 1, GL_FALSE,
                     glm::value_ptr(value));
}
void Shader::set(const char *name, float value) const {
  glUniform1f(location(name), value);
}
void Shader::set(const char *name, bool value) const {
  glUniform1i(location(name), value);
}
void Shader::set(const char *name, int value) const {
  glUniform1i(location(name), value);
}
void Shader::set(const char *name, const glm::vec3 &value) const {
  glUniform3fv(location(name), 1, glm::value_ptr(value));
}
} // namespace topology
