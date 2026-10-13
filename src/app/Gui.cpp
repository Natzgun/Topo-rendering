#include "topology/app/Gui.hpp"
#include <imgui.h>
#include <imgui_impl_glfw.h>
#include <imgui_impl_opengl3.h>
#include <stdexcept>

namespace topology {

Gui::Gui(GLFWwindow* window) {
    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImGui::GetIO().IniFilename = nullptr;
    ImGui::GetIO().ConfigFlags |= ImGuiConfigFlags_NavEnableKeyboard;
    ImFontConfig font;
    font.SizePixels = 17;
    ImGui::GetIO().Fonts->AddFontDefault(&font);
    ImGui::StyleColorsDark();
    auto& style = ImGui::GetStyle();
    style.WindowRounding = 8;
    style.FrameRounding = 5;
    style.GrabRounding = 5;
    style.WindowPadding = {16, 12};
    style.FramePadding = {10, 6};
    style.ItemSpacing = {12, 9};
    style.WindowBorderSize = 0;
    style.Colors[ImGuiCol_WindowBg] = {0.07f, 0.095f, 0.13f, 1};
    style.Colors[ImGuiCol_FrameBg] = {0.12f, 0.17f, 0.23f, 1};
    style.Colors[ImGuiCol_Button] = {0.13f, 0.23f, 0.30f, 1};
    style.Colors[ImGuiCol_ButtonHovered] = {0.19f, 0.37f, 0.44f, 1};
    style.Colors[ImGuiCol_ButtonActive] = {0.15f, 0.48f, 0.51f, 1};
    style.Colors[ImGuiCol_CheckMark] = {0.3f, 0.87f, 0.77f, 1};
    style.Colors[ImGuiCol_SliderGrab] = {0.3f, 0.87f, 0.77f, 1};
    style.Colors[ImGuiCol_SliderGrabActive] = {0.98f, 0.73f, 0.3f, 1};
    style.Colors[ImGuiCol_Text] = {0.88f, 0.93f, 0.96f, 1};
    style.Colors[ImGuiCol_TextDisabled] = {0.57f, 0.66f, 0.74f, 1};
    if (!ImGui_ImplGlfw_InitForOpenGL(window, true)) {
        ImGui::DestroyContext();
        throw std::runtime_error("ImGui GLFW initialization failed");
    }
    if (!ImGui_ImplOpenGL3_Init("#version 330 core")) {
        ImGui_ImplGlfw_Shutdown();
        ImGui::DestroyContext();
        throw std::runtime_error("ImGui OpenGL initialization failed");
    }
}

Gui::~Gui() {
    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplGlfw_Shutdown();
    ImGui::DestroyContext();
}

void Gui::beginFrame() {
    ImGui_ImplOpenGL3_NewFrame();
    ImGui_ImplGlfw_NewFrame();
    ImGui::NewFrame();
}

void Gui::render() {
    ImGui::Render();
    ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
}
} // namespace topology
