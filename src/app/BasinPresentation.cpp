#include "topology/app/BasinView.hpp"
#include <imgui.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <utility>

namespace topology {
std::vector<unsigned> BasinView::selectedMembers() const {
  std::vector<unsigned> ids;
  for (const auto r : navigation_->selection()) {
    const auto &region = partition_->regions.at(r);
    ids.insert(ids.end(), partition_->members.begin() + region.begin, partition_->members.begin() + region.end);
  }
  return ids;
}
void BasinView::confirmMaterial(bool reassign) {
  if (!navigation_ || navigation_->selection().empty() || vetoed()) return;
  const auto &selection = navigation_->selection();
  if (!reassign) {
    conflict_.clear();
    for (const auto r : selection) if (materials_.basinGroups.at(r)) conflict_.push_back(r);
    if (!conflict_.empty()) return;
  }
  previousMaterials_ = materials_;
  constexpr glm::vec3 colors[]{{.13f, .78f, 1.f}, {1.f, .37f, .24f}, {.75f, .51f, .99f}, {.43f, .91f, .35f}};
  const auto color = colors[materials_.rows.size() % std::size(colors)];
  materials_.rows.emplace_back(color, .45f);
  for (const auto r : selection) materials_.basinGroups.at(r) = static_cast<unsigned>(materials_.rows.size());
  conflict_.clear();
  materialDirty_ = true;
}
void BasinView::uploadMaterials() {
  const auto members = navigation_ ? selectedMembers() : std::vector<unsigned>{};
  renderer_->select(renderVolume_, members.empty() ? nullptr : &members, false);
  std::vector<unsigned> groups;
  if (!materials_.rows.empty() && partition_) {
    groups.reserve(partition_->owner.size());
    for (const auto owner : partition_->owner) groups.push_back(materials_.basinGroups.at(owner));
  }
  renderer_->discreteMaterials(groups, materials_.rows);
  materialDirty_ = false;
}
void BasinView::drawComparisonDvr(Viewport viewport, const Camera &camera, const TransferFunction &tf,
                                  float center, float width, float opacity, bool basin, VolumeRenderSettings settings) {
  if (!comparisonReady()) return;
  // Same optical settings for both supports. This renderer belongs to the
  // review; it never overwrites the graph renderer's materials or selection.
  const int bit = basin ? 2 : 1;
  if (comparisonFocus_ != bit) {
    std::vector<unsigned> members;
    members.reserve(comparisonCounts_[bit] + comparisonCounts_[3]);
    for (unsigned i = 0; i < comparison_.size(); ++i)
      if (comparison_[i] & bit) members.push_back(i);
    renderer_->select(renderVolume_, &members, true);
    renderer_->discreteMaterials({}, {});
    renderer_->nodeTransfer(nullptr);
    opaqueUploaded_ = false;
    comparisonFocus_ = bit;
    materialDirty_ = true;
  }
  if (!comparisonTf_ || comparisonTf_->points != tf.points) {
    renderer_->transferFunction(tf);
    comparisonTf_ = tf;
  }
  settings.focusAtMaskEntry = true;
  settings.nodeHighlight = false;
  settings.smoothMask = false;
  renderer_->draw(viewport, camera, center, width, opacity, 0, 0, false, -1, false, settings);
}
void BasinView::drawDvr() {
  if (!renderer_) { ImGui::TextWrapped("Compute basins to open the volume rendering."); return; }
  ImGui::TextWrapped("DVR shows the analysis box only. Drag to rotate.");
  const bool focus = contourMode_ || (navigation_ && !navigation_->selection().empty());
  ImGui::BeginDisabled(!focus);
  ImGui::Combo("Context", &contextMode_, "Original context\0Uniform attenuation\0Isolate selection\0Reveal focus by ray\0");
  if (contextMode_ == 1) ImGui::TextWrapped("Unselected context has reduced extinction.");
  if (contextMode_ == 2) ImGui::TextWrapped("Unselected context is hidden.");
  if (contextMode_ == 3) {
    ImGui::TextWrapped("Modified view: only tissue in front of the focus is attenuated, and only on rays that reach it.");
    ImGui::SliderFloat("Minimum light reaching focus", &focusTransmittance_, .05f, .95f, "%.2f");
  }
  if (contextMode_ != 0 && ImGui::Button("Restore original context")) contextMode_ = 0;
  ImGui::BeginDisabled(contextMode_ != 2);
  ImGui::Checkbox("Opaque inspection (temporary)", &inspectOpaque_);
  ImGui::EndDisabled();
  ImGui::EndDisabled();
  ImGui::SliderFloat("Yaw", &camera_.yaw, -3.14159f, 3.14159f);
  ImGui::SliderFloat("Pitch", &camera_.pitch, -1.4f, 1.4f);
  ImGui::SliderFloat("Distance", &camera_.distance, 3.6f, 12.f);
  if (!std::isfinite(low_) || !std::isfinite(high_) || low_ >= high_) {
    ImGui::TextWrapped("Set finite signal limits with Low < High in Original slice.");
    return;
  }
  const auto remaining = ImGui::GetContentRegionAvail();
  const ImVec2 size{std::max(1.f, remaining.x), std::max(100.f, remaining.y)};
  const auto scale = ImGui::GetIO().DisplayFramebufferScale;
  const glm::ivec2 pixels{std::clamp(int(size.x * scale.x), 1, 2048), std::clamp(int(size.y * scale.y), 1, 2048)};
  if (!framebuffer_) {
    glGenFramebuffers(1, &framebuffer_);
    glGenTextures(1, &dvrTexture_);
  }
  GLint drawFbo = 0;
  glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &drawFbo);
  glBindFramebuffer(GL_DRAW_FRAMEBUFFER, framebuffer_);
  if (pixels != renderSize_) {
    glBindTexture(GL_TEXTURE_2D, dvrTexture_);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, pixels.x, pixels.y, 0, GL_RGBA, GL_UNSIGNED_BYTE, nullptr);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, dvrTexture_, 0);
    if (glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER) != GL_FRAMEBUFFER_COMPLETE) {
      glBindFramebuffer(GL_DRAW_FRAMEBUFFER, static_cast<GLuint>(drawFbo));
      throw std::runtime_error("Cannot allocate DVR framebuffer");
    }
    renderSize_ = pixels;
  }
  if (comparisonTf_) {
    renderer_->transferFunction(TransferFunction{});
    comparisonTf_.reset();
  }
  comparisonFocus_ = 0;
  if (contourMode_) {
    if (contourDirty_) {
      renderer_->select(renderVolume_, &contour_.nodes.at(arcOrder_.at(contourRow_)).members, true);
      if (pinnedArc_ >= 0) {
        std::vector<unsigned> groups(renderVolume_.count, 0);
        for (auto i : contour_.nodes.at(pinnedArc_).members) groups.at(i) = 1;
        renderer_->discreteMaterials(groups, {{.05f,.85f,1.f,.8f}});
      } else renderer_->discreteMaterials({}, {});
      contourDirty_ = false;
    }
  } else if (materialDirty_) uploadMaterials();
  VolumeRenderSettings settings;
  settings.desaturateContext = false;
  settings.smoothMask = false;
  settings.jitter = false;
  settings.contextOpacity = !focus ? 1.f : contextMode_ == 1 ? .15f : contextMode_ == 2 ? 0.f : 1.f;
  settings.revealFocus = focus && contextMode_ == 3;
  settings.focusAtMaskEntry = true;
  settings.focusTransmittance = focusTransmittance_;
  settings.nodeHighlight = focus && contextMode_ == 2 && inspectOpaque_;
  auto opaque = TransferFunction{};
  opaque.points.fill({.90f, .90f, .90f, 2.f});
  if (settings.nodeHighlight != opaqueUploaded_) {
    renderer_->nodeTransfer(settings.nodeHighlight ? &opaque : nullptr);
    opaqueUploaded_ = settings.nodeHighlight;
  }
  if (contourMode_) {
    settings.nodeHighlight = settings.desaturateContext = true;
    settings.contextOpacity = contextMode_ == 2 ? 0.f : contextMode_ == 1 ? .1f : 1.f;
    settings.desaturateContext = contextMode_ == 1;
    renderer_->nodeTransfer(nullptr); opaqueUploaded_ = false;
  }
  const float center = static_cast<float>((double(low_) + high_) * .5);
  const float width = static_cast<float>(std::min(double(high_) - low_, double(std::numeric_limits<float>::max())));
  renderer_->draw({0, 0, pixels.x, pixels.y}, camera_, center, width, 1, 0, 0, false, -1, false, settings);
  glBindFramebuffer(GL_DRAW_FRAMEBUFFER, static_cast<GLuint>(drawFbo));
  ImGui::Image(static_cast<ImTextureID>(dvrTexture_), size, {0, 1}, {1, 0});
  if (ImGui::IsItemHovered() && ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
    const auto delta = ImGui::GetIO().MouseDelta;
    camera_.yaw = std::remainder(camera_.yaw - delta.x * .008f, 6.2831853f);
    camera_.pitch = std::clamp(camera_.pitch + delta.y * .008f, -1.4f, 1.4f);
  }
}
void BasinView::drawMaterials() {
  if (!navigation_ || partition_->constantField) return;
  if (!ImGui::CollapsingHeader("Confirmed materials and reviewed export")) return;
  const auto &selection = navigation_->selection();
  const bool canReview = !selection.empty() && !navigation_->candidate() && !vetoed();
  ImGui::BeginDisabled(!canReview || !conflict_.empty());
  if (ImGui::Button("Confirm material for selection")) confirmMaterial(false);
  ImGui::EndDisabled();
  if (!conflict_.empty()) {
    ImGui::TextWrapped("%zu selected basins already belong to confirmed materials.", conflict_.size());
    if (ImGui::Button("Reassign overlapping basins")) confirmMaterial(true);
    ImGui::SameLine();
    if (ImGui::Button("Cancel reassignment")) conflict_.clear();
  }
  if (previousMaterials_ && ImGui::Button("Undo group assignment")) {
    auto before = std::move(*previousMaterials_);
    // Keep appearance edits to surviving groups; undo membership, not colors.
    std::copy_n(materials_.rows.begin(), before.rows.size(), before.rows.begin());
    materials_ = std::move(before);
    previousMaterials_.reset(); conflict_.clear(); materialDirty_ = true;
  }
  std::vector<unsigned> counts(materials_.rows.size() + 1);
  for (const auto id : materials_.basinGroups) ++counts[id];
  for (unsigned i = 0; i < materials_.rows.size(); ++i) if (counts[i + 1]) {
    auto &row = materials_.rows[i];
    ImGui::PushID(static_cast<int>(i));
    ImGui::Text("Material %u | %u basins", i + 1, counts[i + 1]);
    materialDirty_ |= ImGui::ColorEdit3("Color", &row.x);
    materialDirty_ |= ImGui::SliderFloat("Peak extinction (1/mm)", &row.w, 0, 2);
    ImGui::PopID();
  }
  ImGui::SeparatorText("Export reviewed mask");
  ImGui::TextWrapped("Inspect the source cuts before confirming. Material assignment is not mask review.");
  ImGui::BeginDisabled(!canReview);
  if (ImGui::Button("I reviewed these cuts; confirm mask")) { reviewed_ = selection; exportStatus_.clear(); }
  ImGui::EndDisabled();
  if (!reviewed_.empty()) ImGui::Text("Reviewed union: %zu basins", reviewed_.size());
  ImGui::InputText("Export parent folder", exportParent_.data(), exportParent_.size());
  ImGui::BeginDisabled(!canReview || reviewed_.empty() || reviewed_ != selection);
  if (ImGui::Button("Export reviewed union")) exportReview();
  ImGui::EndDisabled();
  if (!exportStatus_.empty()) ImGui::TextWrapped("%s", exportStatus_.c_str());
}
void BasinView::exportReview() {
  if (!navigation_ || reviewed_.empty() || reviewed_ != navigation_->selection() || navigation_->candidate() || vetoed()) return;
  std::filesystem::path folder;
  try {
    if (!exportParent_[0]) throw std::invalid_argument("Choose an existing export parent folder");
    auto pattern = (std::filesystem::path(exportParent_.data()) / "basin-review-XXXXXX").string();
    if (!mkdtemp(pattern.data())) throw std::runtime_error("Cannot create export directory");
    folder = pattern;
    auto ids = selectedMembers();
    for (auto &i : ids) i = renderVolume_.sourceIds.at(i);
    std::sort(ids.begin(), ids.end());
    writeResearchMask(*series_, ids, folder / "reviewed.nii.gz");
    const auto &initial = partition_->regions.at(reviewed_.front());
    std::vector<unsigned> proposed;
    proposed.reserve(initial.end - initial.begin);
    for (auto j = initial.begin; j < initial.end; ++j)
      proposed.push_back(renderVolume_.sourceIds.at(partition_->members.at(j)));
    writeResearchMask(*series_, proposed, folder / "proposal.nii.gz");
    std::ofstream manifest(folder / "review.txt");
    manifest << std::setprecision(std::numeric_limits<double>::max_digits10)
             << "schema=basin-review-v1\nstatus=human_confirmed\noutside_roi=not_evaluated\n"
             << "source_sha256=" << sourceSha256_ << '\n'
             << "sequence=" << (series_->sequence == ResearchSequence::Ct ? "CT" : series_->sequence == ResearchSequence::Flair ? "FLAIR" : "MRA")
             << "\nchannel=" << (series_->channel ? std::to_string(*series_->channel) : "none")
             << "\nbackend=TTK PL DescendingManifold, port 3, one thread\nbackend_build=" << TOPOLOGY_BASIN_BUILD
             << "\nsigma_mm=1\nq=" << partition_->q << "\nthreshold=" << partition_->threshold
             << "\norder=" << (partition_->threshold > 0 ? "simplifier_output" : "scalar_then_source_id")
             << "\nmedian=" << normalization_.median << "\niqr=" << normalization_.iqr
             << "\ncalibration_samples=" << normalization_.samples << '\n';
    const auto writeBox = [&](const char *key, const VolumeBox &b) {
      manifest << key << '=' << b.low.x << ' ' << b.low.y << ' ' << b.low.z << ' '
               << b.high.x << ' ' << b.high.y << ' ' << b.high.z << '\n';
    };
    writeBox("roi_low_high_exclusive", roi_);
    if (positive_) manifest << "positive_mark=" << positive_->x << ' ' << positive_->y << ' ' << positive_->z << '\n';
    if (negative_) manifest << "negative_mark=" << negative_->x << ' ' << negative_->y << ' ' << negative_->z << '\n';
    if (calibration_) writeBox("calibration_low_high_exclusive", *calibration_);
    manifest << "proposal_minimum_source_id=" << initial.minimumSourceId << '\n';
    for (const auto r : reviewed_) manifest << "reviewed_minimum_source_id=" << partition_->regions.at(r).minimumSourceId << '\n';
    manifest << "proposal_sha256=" << researchFileSha256(folder / "proposal.nii.gz")
             << "\nreviewed_sha256=" << researchFileSha256(folder / "reviewed.nii.gz") << '\n';
    manifest.close();
    if (!manifest) throw std::runtime_error("Cannot save review provenance");
    exportStatus_ = "Saved reviewed union and original proposal to " + folder.string();
  } catch (const std::exception &e) {
    std::error_code ignored;
    if (!folder.empty()) {
      for (const auto *name : {"proposal.nii.gz", "reviewed.nii.gz", "review.txt"})
        std::filesystem::remove(folder / name, ignored);
      std::filesystem::remove(folder, ignored);
    }
    exportStatus_ = e.what();
  }
}
} // namespace topology
