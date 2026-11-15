#include "topology/graphics/Window.hpp"
#include <iostream>
#include <stdexcept>

namespace topology {

Window::Window(bool hidden) {
  glfwSetErrorCallback([](int, const char *message) {
    std::cerr << "GLFW: " << message << '\n';
  });
  if (!glfwInit())
    throw std::runtime_error(
        "Cannot initialize GLFW; check DISPLAY and graphics drivers");
  glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 4);
  glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
  glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
  glfwWindowHint(GLFW_SAMPLES, 4);
  glfwWindowHint(GLFW_VISIBLE, hidden ? GLFW_FALSE : GLFW_TRUE);
  handle_ = glfwCreateWindow(1440, 960, "Topology Lab | Reeb graphs & Mapper",
                              nullptr, nullptr);
  if (!handle_) {
    // Legacy DVR/topology remain available on drivers without PPLL support.
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
    handle_ = glfwCreateWindow(1440, 960, "Topology Lab | Reeb graphs & Mapper",
                              nullptr, nullptr);
  }
  if (!handle_) {
    glfwTerminate();
    throw std::runtime_error("Cannot create an OpenGL 3.3 window");
  }
  glfwSetWindowSizeLimits(handle_, 1000, 760, GLFW_DONT_CARE, GLFW_DONT_CARE);
  glfwMakeContextCurrent(handle_);
  glfwSwapInterval(hidden ? 0 : 1);
}

Window::~Window() {
  if (handle_)
    glfwDestroyWindow(handle_);
  glfwTerminate();
}
} // namespace topology
