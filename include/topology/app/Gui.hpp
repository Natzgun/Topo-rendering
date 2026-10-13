#pragma once
#include "topology/graphics/Window.hpp"

namespace topology {

class Gui {
public:
    explicit Gui(GLFWwindow* window);
    ~Gui();
    Gui(const Gui&) = delete;
    Gui& operator=(const Gui&) = delete;
    void beginFrame();
    void render();
};

} // namespace topology
