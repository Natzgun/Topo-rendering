#include "topology/app/Gui.hpp"
#include "topology/app/MedicalView.hpp"
#include "topology/graphics/Window.hpp"
#include <imgui.h>
#include <imgui_internal.h>
#include <chrono>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool value, const char *message) {
  if (!value) throw std::runtime_error(message);
}
}

int main(int argc, char **argv) {
  try {
    require(argc == 2, "Expected a CT fixture directory");
    topology::Window window(true);
    topology::Gui gui(window.handle());
    topology::MedicalView view(argv[1], 1, 0, 5, -1);
    const auto frame = [&](bool openDomain = false) {
      glfwPollEvents();
      gui.beginFrame();
      if (openDomain) {
        // Use the trigger's real ID scope, without depending on pixel coordinates.
        ImGui::Begin("CT header");
        ImGui::OpenPopup("Analysis domain");
        ImGui::End();
      }
      int width, height;
      glfwGetFramebufferSize(window.handle(), &width, &height);
      glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
      view.frame(width, height);
      gui.render();
      glfwSwapBuffers(window.handle());
    };
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(20);
    while (!view.ready() && std::chrono::steady_clock::now() < deadline) {
      frame();
      require(view.error().empty(), view.error().c_str());
    }
    require(view.ready(), "CT preview did not become ready");
    for (const auto size : {ImVec2(1000, 760), ImVec2(1440, 960)}) {
      glfwSetWindowSize(window.handle(), int(size.x), int(size.y));
      frame();
      frame(true);
      frame(); // Settle popup auto-sizing before checking its final geometry.
      auto &context = *ImGui::GetCurrentContext();
      ImGuiWindow *popup = nullptr;
      for (auto *candidate : context.Windows)
        if (candidate->Active && (candidate->Flags & ImGuiWindowFlags_Popup)) popup = candidate;
      require(popup != nullptr, "ROI popup did not open");
      const auto display = ImGui::GetIO().DisplaySize;
      require(popup->Pos.x >= 0 && popup->Pos.y >= 0 &&
                  popup->Pos.x + popup->Size.x <= display.x &&
                  popup->Pos.y + popup->Size.y <= display.y,
              "ROI popup escaped the viewport");
      require(popup->ScrollMax.x == 0, "ROI popup content overflows horizontally");
      auto *annotations = ImGui::GetBackgroundDrawList();
      require(!annotations->VtxBuffer.empty(), "Scene labels bypass the popup-safe annotation layer");
      auto *draw = ImGui::GetDrawData();
      int annotationIndex = -1, popupIndex = -1;
      for (int i = 0; i < draw->CmdListsCount; ++i) {
        if (draw->CmdLists[i] == annotations) annotationIndex = i;
        if (draw->CmdLists[i] == popup->DrawList) popupIndex = i;
      }
      require(annotationIndex >= 0 && popupIndex > annotationIndex,
              "Scene annotations render on top of the ROI popup");
      require(context.NavWindow == popup && context.NavId != 0,
              "ROI controls did not receive keyboard focus");
      popup->StateStorage.SetInt(popup->GetID("Cache"), 1);
      popup->StateStorage.SetInt(popup->GetID("ROI help"), 1);
      frame();
      frame();
      require(popup->Pos.y + popup->Size.y <= ImGui::GetIO().DisplaySize.y && popup->ScrollMax.x == 0,
              "Expanded help made the ROI popup overflow");
      ImGui::GetIO().AddKeyEvent(ImGuiKey_Escape, true);
      frame();
      ImGui::GetIO().AddKeyEvent(ImGuiKey_Escape, false);
      frame();
      require(!ImGui::IsPopupOpen(nullptr, ImGuiPopupFlags_AnyPopupId | ImGuiPopupFlags_AnyPopupLevel),
              "Escape did not close the ROI popup");
      require(glGetError() == GL_NO_ERROR, "Medical popup rendering caused an OpenGL error");
    }
    std::cout << "PASS ROI popup bounds, scene layering, keyboard focus and dismissal\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
