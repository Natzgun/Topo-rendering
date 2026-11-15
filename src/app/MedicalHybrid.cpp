#include "topology/app/MedicalView.hpp"
#include <imgui.h>

namespace topology {
void MedicalView::hybridEditor() {
  ImGui::SetNextWindowSizeConstraints({0, 0}, {460, ImGui::GetIO().DisplaySize.y - 32});
  if (!ImGui::BeginPopup("Hybrid surfaces and volume")) return;
  const bool supported = volumeRenderer_.hybridSupported();
  ImGui::BeginDisabled(!supported);
  if (ImGui::Checkbox("Enable hybrid mesh + DVR", &hybridSettings_.enabled))
    hybridError_.clear();
  ImGui::EndDisabled();
  if (!supported) ImGui::TextWrapped("Hybrid PPLL requires OpenGL 4.3. Standard DVR remains available.");
  ImGui::Checkbox("Volume contribution", &hybridSettings_.volume);
  ImGui::SameLine();
  ImGui::Checkbox("Mesh contribution", &hybridSettings_.surfaces);
  ImGui::SliderFloat("Mesh opacity", &hybridSettings_.opacity, 0, 1, "%.2f");
  if (source_) for (int label : source_->organs) {
    ImGui::PushID(label);
    ImGui::Checkbox(organName(*source_, label), &segmentationGuide_.visible[label]);
    ImGui::SameLine();
    ImGui::ColorEdit3("Mesh color", &segmentationGuide_.colors[label].x,
                      ImGuiColorEditFlags_NoInputs);
    ImGui::PopID();
  }
  ImGui::TextWrapped("Colors and label visibility are shared with dataset guides. Disable the volume guide to compare meshes against unmodified DVR.");
  int budget = static_cast<int>(hybridSettings_.memoryMiB);
  if (ImGui::SliderInt("Node pool (MiB)", &budget, 16, 512))
    hybridSettings_.memoryMiB = static_cast<unsigned>(budget);
  ImGui::Text("Surface triangles: %zu", volumeRenderer_.hybridTriangles());
  if (ImGui::Button("Read GPU statistics")) hybridStats_ = volumeRenderer_.hybridStats();
  ImGui::TextWrapped("Last read: %u fragments | %u pool overflow | %u long lists",
              hybridStats_.fragments, hybridStats_.overflow, hybridStats_.longLists);
  ImGui::TextWrapped("Magenta means an invalid hybrid frame: node pool exhausted or more than 128 surface fragments at a pixel. Increase the pool for overflow; hide meshes or change the view for long lists.");
  if (!hybridError_.empty()) ImGui::TextWrapped("Hybrid disabled: %s", hybridError_.c_str());
  ImGui::Separator();
  ImGui::TextWrapped("Meshes follow voxel-cell boundaries of dataset labels (no smoothing). First activation builds their geometry in the current CT crop; crop edges close the surfaces.");
  ImGui::TextWrapped("Global/local transfer controls still apply to DVR. CT slices and branch picking remain volume-only, even when meshes are visible.");
  ImGui::EndPopup();
}
} // namespace topology
