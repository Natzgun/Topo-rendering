#pragma once
#define GLFW_INCLUDE_NONE
#include <GLFW/glfw3.h>

namespace topology {

class Window {
public:
    explicit Window(bool hidden = false);
    ~Window();
    Window(const Window&) = delete;
    Window& operator=(const Window&) = delete;
    GLFWwindow* handle() const { return handle_; }
private:
    GLFWwindow* handle_ = nullptr;
};

} // namespace topology
