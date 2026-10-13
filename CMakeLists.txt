cmake_minimum_required(VERSION 3.20)
project(TopologyLab VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Debug CACHE STRING "Build type" FORCE)
endif()

option(TOPOLOGY_BUILD_VIEWER "Build the interactive OpenGL viewer" ON)
find_path(GLM_INCLUDE_DIR glm/glm.hpp REQUIRED)

# The mathematical code has no windowing or OpenGL dependency.
add_library(topology_core src/geometry/Surface.cpp src/topology/Graph.cpp
    src/topology/Mapper.cpp src/topology/LevelSet.cpp)
target_include_directories(topology_core PUBLIC include ${GLM_INCLUDE_DIR})
target_compile_options(topology_core PRIVATE -Wall -Wextra -Wpedantic)

if(TOPOLOGY_BUILD_VIEWER)
    find_package(OpenGL REQUIRED)
    find_package(PkgConfig REQUIRED)
    pkg_check_modules(GLFW REQUIRED IMPORTED_TARGET glfw3)
    add_library(imgui STATIC vendor/imgui/imgui.cpp vendor/imgui/imgui_draw.cpp
        vendor/imgui/imgui_tables.cpp vendor/imgui/imgui_widgets.cpp
        vendor/imgui/backends/imgui_impl_glfw.cpp
        vendor/imgui/backends/imgui_impl_opengl3.cpp)
    target_include_directories(imgui PUBLIC vendor/imgui vendor/imgui/backends)
    target_link_libraries(imgui PUBLIC PkgConfig::GLFW OpenGL::GL ${CMAKE_DL_LIBS})

    add_executable(topology_lab src/main.cpp src/app/Application.cpp src/app/Gui.cpp
        src/graphics/Window.cpp src/graphics/Shader.cpp src/graphics/Buffer.cpp
        src/graphics/Renderer.cpp)
    target_link_libraries(topology_lab PRIVATE topology_core imgui)
    target_compile_definitions(topology_lab PRIVATE
        TOPOLOGY_SHADER_DIR="${CMAKE_CURRENT_SOURCE_DIR}/shaders")
    target_compile_options(topology_lab PRIVATE -Wall -Wextra -Wpedantic)
endif()

include(CTest)
if(BUILD_TESTING)
    add_executable(topology_tests tests/TopologyTests.cpp)
    target_link_libraries(topology_tests PRIVATE topology_core)
    add_test(NAME topology_invariants COMMAND topology_tests)
endif()
