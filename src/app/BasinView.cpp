#include "topology/app/BasinView.hpp"
#include <imgui.h>
#include "topology/topology/GraphLayout.hpp"
#include "topology/medical/SliceRegion.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <stdexcept>

namespace topology {
namespace {
constexpr ImVec4 addedColor{.44f, 1.f, .43f, 1};
constexpr ImVec4 lostColor{1.f, .46f, .84f, 1};
constexpr ImVec4 focusColor{.30f, .95f, .94f, 1};
constexpr ImVec4 neighborColor{1, .72f, .26f, 1};
constexpr ImVec4 comparisonColors[]{{}, {.97f, .50f, .88f, 1}, {1.f, .77f, .34f, 1}, {.30f, .95f, .94f, 1}};
}
BasinView::BasinView(const BasinViewOptions &o, bool autoCompute) {
  if (!o.roi || !o.sequence) throw std::invalid_argument("Basin view requires a sequence and an analysis box");
  series_ = std::make_shared<ResearchSeries>(loadResearchSeries(o.image, *o.sequence, o.channel));
  normalization_ = calibrateResearchSeries(*series_, o.calibration, o.zeroBackground);
  calibration_ = o.calibration;
  sourceSha256_ = researchFileSha256(series_->image);
  camera_.distance = 5.f;
  exportParent_[0] = '.';
  roi_ = *o.roi;
  graphSupport_ = o.graphSupport;
  const auto d = series_->dimensions;
  for (int a = 0; a < 3; ++a)
    if (roi_.low[a] < 0 || roi_.high[a] < 2 || roi_.high[a] > d[a] || roi_.low[a] >= roi_.high[a] - 1)
      throw std::invalid_argument("Basin box must contain at least two native samples per axis and lie inside the source");
  slice_ = roi_.low.z + (roi_.high.z - roi_.low.z) / 2;
  seedInput_ = glm::ivec2(roi_.low + (roi_.high - roi_.low) / 2);
  if (graphSupport_) {
    const auto extent = roi_.high - roi_.low;
    const auto seed = graphSupport_->seed - roi_.low;
    if (glm::any(glm::lessThan(seed, glm::ivec3(0))) || glm::any(glm::greaterThanEqual(seed, extent)) ||
        graphSupport_->mask.size() != std::size_t(extent.x) * extent.y * extent.z ||
        graphSupport_->mask[(std::size_t(seed.z) * extent.y + seed.y) * extent.x + seed.x] != 1)
      throw std::invalid_argument("Graph snapshot does not contain the shared seed in the analysis box");
    seedInput_ = glm::ivec2(graphSupport_->seed);
    slice_ = graphSupport_->seed.z;
  }
  if (*o.sequence == ResearchSequence::Ct) { low_ = -160; high_ = 240; }
  else {
    const auto [min, max] = std::minmax_element(series_->original.begin(), series_->original.end());
    low_ = *min; high_ = *max;
  }
  if (autoCompute) compute();
}
BasinView::~BasinView() {
  if (texture_) glDeleteTextures(1, &texture_);
  if (dvrTexture_) glDeleteTextures(1, &dvrTexture_);
  if (framebuffer_) glDeleteFramebuffers(1, &framebuffer_);
}
void BasinView::compute() {
  if (!ready()) return;
  error_.clear(); decision_.clear();
  leakSweep_.reset(); beforeLeakSlice_.reset(); markMode_ = Mark::None;
  comparison_.clear(); disagreementSlice_.reset(); showComparison_ = false;
  comparisonFocus_ = 0;
  navigation_.reset(); partition_.reset(); dirty_ = true;
  materialDirty_ = true;
  materials_ = {}; previousMaterials_.reset(); conflict_.clear(); reviewed_.clear(); exportStatus_.clear();
  if (!basinBackendAvailable()) { error_ = "TTK basin modules unavailable in this build."; return; }
  pending_ = std::async(std::launch::async, [series = series_, box = roi_, norm = normalization_, q = qs_[qIndex_]] {
    return minimumBasins(researchEdgeField(*series, box, norm), q);
  });
}
void BasinView::setLeakMark(glm::ivec3 point) {
  if (markMode_ == Mark::None || !ready() || !navigation_) return;
  const bool target = markMode_ == Mark::Target;
  const auto &other = target ? negative_ : positive_;
  if (!navigation_->ownerAt(point) || (other && *other == point)) {
    leakError_ = "Choose a point inside the box, distinct from the other mark.";
    return;
  }
  (target ? positive_ : negative_) = point;
  markMode_ = Mark::None;
  leakSweep_.reset(); beforeLeakSlice_.reset(); leakError_.clear();
  reviewed_.clear(); conflict_.clear(); exportStatus_.clear(); dirty_ = true;
}
bool BasinView::vetoed(std::optional<unsigned> candidate) const {
  if (!negative_ || !navigation_) return false;
  const auto excluded = navigation_->ownerAt(*negative_);
  return excluded && (excluded == candidate || navigation_->selected(*excluded));
}
void BasinView::startLeakSweep() {
  if (!ready() || !positive_ || !negative_ || !navigation_ || markMode_ != Mark::None) return;
  showComparison_ = false;
  beforeLeakSlice_ = slice_;
  leakSweep_.reset(); leakError_.clear(); dirty_ = true;
  pendingSweep_ = std::async(std::launch::async,
      [series = series_, box = roi_, norm = normalization_, positive = *positive_, negative = *negative_] {
    const auto field = researchEdgeField(*series, box, norm);
    if (field.minimum == field.maximum) return LeakSweep{std::nullopt, true};
    const auto plus = field.index(positive - box.low), minus = field.index(negative - box.low);
    std::vector<BasinPartition> levels;
    for (const auto q : qs_) levels.push_back(minimumBasins(field, q));
    return LeakSweep{firstMarkedBasinLeak(levels, plus, minus), false};
  });
}
void BasinView::receiveLeakSweep() {
  if (!pendingSweep_.valid() || pendingSweep_.wait_for(std::chrono::seconds(0)) != std::future_status::ready) return;
  try {
    leakSweep_ = pendingSweep_.get();
    if (leakSweep_->first) { goTo(negative_->z); showLeakCut_ = true; }
  } catch (const std::exception &e) { leakError_ = e.what(); }
}
void BasinView::drawLeakInspector() {
  if (!ImGui::CollapsingHeader("Inspect first leak")) return;
  ImGui::TextWrapped("Mark one point inside the target (+) and one in the neighbor to exclude (-). The sweep tests the target's basin, not your edited union.");
  ImGui::BeginDisabled(!ready() || !navigation_ || partition_->constantField);
  if (ImGui::Button("Mark target (+)")) { markMode_ = Mark::Target; showLeakCut_ = true; }
  ImGui::SameLine();
  if (ImGui::Button("Mark neighbor (-)")) { markMode_ = Mark::Neighbor; showLeakCut_ = true; }
  if (markMode_ != Mark::None) {
    ImGui::TextWrapped("Click the point in Original slice, or enter coordinates at the current k.");
    if (ImGui::Button("Cancel marking")) markMode_ = Mark::None;
  }
  const auto describe = [](const char *label, const std::optional<glm::ivec3> &p) {
    if (p) ImGui::Text("%s: (%d, %d, %d)", label, p->x, p->y, p->z);
    else ImGui::Text("%s: not marked", label);
  };
  describe("Target (+)", positive_); describe("Neighbor (-)", negative_);
  ImGui::BeginDisabled(!positive_ || !negative_ || markMode_ != Mark::None);
  if (ImGui::Button("Run persistence sweep")) startLeakSweep();
  ImGui::EndDisabled();
  if (positive_ || negative_) {
    ImGui::SameLine();
    if (ImGui::Button("Clear marks")) {
      positive_.reset(); negative_.reset(); leakSweep_.reset(); beforeLeakSlice_.reset();
      markMode_ = Mark::None; leakError_.clear(); dirty_ = true;
    }
  }
  ImGui::EndDisabled();
  if (pendingSweep_.valid()) ImGui::TextUnformatted("Testing q = 0, 0.02, 0.05, 0.10...");
  if (!leakError_.empty()) ImGui::TextWrapped("%s", leakError_.c_str());
  if (leakSweep_) {
    if (leakSweep_->constant) ImGui::TextWrapped("Constant field: no boundary evidence.");
    else if (!leakSweep_->first) ImGui::TextWrapped("No leak at the marked point in the tested levels. This does not certify the boundary.");
    else if (const auto &leak = *leakSweep_->first; !leak.step)
      ImGui::TextWrapped("Already mixed at q=0. No preceding level to compare.");
    else {
      ImGui::Text("First marked leak: q=%.2f (previous q=%.2f)", qs_[leak.step], qs_[leak.step-1]);
      ImGui::TextColored(addedColor, "Added: %zu voxels", leak.added.size());
      ImGui::TextColored(lostColor, "Lost: %zu voxels", leak.lost.size());
      if (!contours_) ImGui::TextWrapped("Enable Contours to see the change in the slice.");
    }
    if (leakSweep_->first && pinned_) ImGui::Text("Slice pinned; negative mark is at k=%d.", negative_->z);
    if (ImGui::Button("Close sweep preview")) {
      leakSweep_.reset(); goTo(beforeLeakSlice_); beforeLeakSlice_.reset();
    }
  }
  if (vetoed()) ImGui::TextWrapped("Selection contains the negative mark. Choose another support or remove the mark before confirming or exporting.");
}
void BasinView::goTo(std::optional<int> k) {
  if (!pinned_ && k) slice_ = *k;
  dirty_ = true;
}
void BasinView::selectRegion(unsigned r) {
  showComparison_ = false;
  leakSweep_.reset(); beforeLeakSlice_.reset();
  navigation_->selectRegion(r);
  materialDirty_ = true; reviewed_.clear(); conflict_.clear(); exportStatus_.clear();
  regionInput_ = static_cast<int>(r);
  decision_.clear();
  goTo(navigation_->selectionSlice());
}
void BasinView::updateGraphComparison() {
  if (!graphSupport_ || !partition_ || partition_->constantField) return;
  const auto owner = navigation_->ownerAt(graphSupport_->seed).value();
  const auto &mask = graphSupport_->mask;
  const auto plane = std::size_t(renderVolume_.dimensions.x) * renderVolume_.dimensions.y;
  std::vector<std::size_t> disagreement(renderVolume_.dimensions.z);
  comparisonCounts_.fill(0);
  comparison_.resize(mask.size());
  for (std::size_t i = 0; i < mask.size(); ++i) {
    const unsigned category = (mask[i] != 0) + 2 * unsigned(partition_->owner.at(i) == owner);
    comparison_[i] = static_cast<uint8_t>(category);
    ++comparisonCounts_[category];
    disagreement[i / plane] += category == 1 || category == 2;
  }
  const auto best = std::max_element(disagreement.begin(), disagreement.end());
  if (*best) disagreementSlice_ = roi_.low.z + static_cast<int>(best - disagreement.begin());
  selectRegion(owner);
  showComparison_ = true;
  goTo(disagreementSlice_.value_or(graphSupport_->seed.z));
  showLeakCut_ = true;
}
void BasinView::drawGraphComparison() {
  if (!graphSupport_) return;
  if (!ImGui::CollapsingHeader("Graph vs. basins", ImGuiTreeNodeFlags_DefaultOpen)) return;
  const auto seed = graphSupport_->seed;
  ImGui::TextWrapped("%s vs. the basin at (%d, %d, %d). Both use the same CT box.",
                     graphSupport_->method.c_str(), seed.x, seed.y, seed.z);
  if (comparison_.empty()) {
    ImGui::TextWrapped(partition_ && partition_->constantField ? "No basin proposal: constant edge field."
                                                              : "Compute basins to compare the two proposals.");
    return;
  }
  if (ImGui::Checkbox("Show comparison in Original slice", &showComparison_)) {
    dirty_ = true;
    if (showComparison_) showLeakCut_ = true;
  }
  ImGui::TextColored(comparisonColors[1], "Graph only: %zu", comparisonCounts_[1]);
  ImGui::TextColored(comparisonColors[2], "Basin only: %zu", comparisonCounts_[2]);
  ImGui::TextColored(comparisonColors[3], "Both: %zu", comparisonCounts_[3]);
  if (disagreementSlice_) {
    ImGui::BeginDisabled(pinned_);
    if (ImGui::Button("Go to most different slice")) {
      showComparison_ = showLeakCut_ = true;
      goTo(disagreementSlice_);
    }
    ImGui::EndDisabled();
    if (pinned_) ImGui::Text("Slice pinned; most different slice is k=%d.", *disagreementSlice_);
  } else ImGui::TextWrapped("The proposals contain the same native voxels.");
  if (!contours_ && showComparison_) ImGui::TextWrapped("Enable Contours to see both proposals.");
  ImGui::TextWrapped("The comparison uses the original seed proposals, not edits or confirmed materials.");
}
void BasinView::drawComparisonContours(int localSlice, glm::vec2 position, glm::vec2 size, float aspect) const {
  const auto dims = renderVolume_.dimensions;
  if (!comparisonReady() || localSlice < 0 || localSlice >= dims.z) return;
  auto *draw = ImGui::GetBackgroundDrawList();
  const auto end = position + size;
  draw->PushClipRect({position.x, position.y}, {end.x, end.y}, true);
  const auto pixel = [&](int x, int y) {
    const auto uv = sliceScreenUv({float(x) / dims.x, float(y) / dims.y}, aspect);
    return ImVec2(position.x + uv.x * size.x, position.y + (1 - uv.y) * size.y);
  };
  const auto base = std::size_t(localSlice) * dims.x * dims.y;
  const auto category = [&](int x, int y) -> unsigned {
    if (x < 0 || y < 0 || x >= dims.x || y >= dims.y) return 0;
    return comparison_[base + std::size_t(y) * dims.x + x];
  };
  // Color boundary centers as in the basin slice; coalesce adjacent samples.
  for (int y = 0; y < dims.y; ++y) {
    int first = 0;
    unsigned previous = 0;
    for (int x = 0; x <= dims.x; ++x) {
      auto current = category(x, y);
      if (current && current == category(x-1,y) && current == category(x+1,y) &&
          current == category(x,y-1) && current == category(x,y+1)) current = 0;
      if (current == previous) continue;
      if (previous) draw->AddRectFilled(pixel(first, y + 1), pixel(x, y), ImGui::GetColorU32(comparisonColors[previous]));
      first = x;
      previous = current;
    }
  }
  draw->PopClipRect();
}
void BasinView::uploadSlice() {
  const auto d = series_->dimensions;
  const auto stride = std::size_t(d.x) * d.y;
  const auto start = stride * slice_;
  std::vector<uint8_t> rgb(stride * 3);
  const auto neighbor = navigation_ ? navigation_->neighbor() : std::nullopt;
  std::vector<uint8_t> kind;
  const bool compare = showComparison_ && !comparison_.empty();
  if (contourMode_) {
    if(contours_ && slice_>=roi_.low.z && slice_<roi_.high.z){ kind.resize(stride); for(int y=roi_.low.y;y<roi_.high.y;++y) for(int x=roi_.low.x;x<roi_.high.x;++x){ const int row=sampleArc_[renderVolume_.index(glm::ivec3(x,y,slice_)-roi_.low)]; if(row==contourRow_) kind[std::size_t(y)*d.x+x]=2; else if(row>=0 && int(arcOrder_[row])==pinnedArc_) kind[std::size_t(y)*d.x+x]=1; } }
  } else if (contours_ && compare && slice_ >= roi_.low.z && slice_ < roi_.high.z) {
    kind.resize(stride);
    const auto extent = roi_.high - roi_.low;
    const auto base = std::size_t(slice_ - roi_.low.z) * extent.x * extent.y;
    for (int y = 0; y < extent.y; ++y)
      std::copy_n(comparison_.begin() + base + std::size_t(y) * extent.x, extent.x,
                  kind.begin() + std::size_t(y + roi_.low.y) * d.x + roi_.low.x);
  } else if (contours_ && !compare && leakSweep_ && leakSweep_->first && leakSweep_->first->step > 0 &&
      slice_ >= roi_.low.z && slice_ < roi_.high.z) {
    kind.resize(stride);
    const auto extent = roi_.high - roi_.low;
    const unsigned plane = extent.x * extent.y, base = (slice_ - roi_.low.z) * plane;
    const auto paint = [&](const std::vector<unsigned> &ids, uint8_t label) {
      for (auto it = std::lower_bound(ids.begin(), ids.end(), base); it != ids.end() && *it < base + plane; ++it) {
        const auto i = *it - base;
        kind[std::size_t(roi_.low.y + i / extent.x) * d.x + roi_.low.x + i % extent.x] = label;
      }
    };
    paint(leakSweep_->first->added, 3);
    paint(leakSweep_->first->lost, 4);
  } else if (contours_ && !compare && navigation_ && !navigation_->selection().empty()) {
    kind.resize(stride);
    if (slice_ >= roi_.low.z && slice_ < roi_.high.z)
      for (int y = roi_.low.y; y < roi_.high.y; ++y) for (int x = roi_.low.x; x < roi_.high.x; ++x) {
        const auto r = navigation_->ownerAt({x, y, slice_});
        if (r) kind[std::size_t(y) * d.x + x] = navigation_->selected(*r) ? 1 : (r == neighbor ? 2 : 0);
      }
  }
  for (int y = 0; y < d.y; ++y) for (int x = 0; x < d.x; ++x) {
    const auto i = std::size_t(y) * d.x + x;
    const double signal = series_->original[start + i];
    const auto t = std::isfinite(low_) && std::isfinite(high_) && high_ > low_ ? std::clamp((signal - low_) / (double(high_) - low_), 0., 1.) : 0.;
    auto *color = &rgb[3 * i];
    std::fill_n(color, 3, static_cast<uint8_t>(t * 255));
    if (!kind.empty() && kind[i] && (!x || !y || x == d.x - 1 || y == d.y - 1 ||
        kind[i] != kind[i - 1] || kind[i] != kind[i + 1] ||
        kind[i] != kind[i - d.x] || kind[i] != kind[i + d.x])) {
      const auto c = !contourMode_ && compare ? comparisonColors[kind[i]] : kind[i] == 1 ? focusColor : kind[i] == 2 ? neighborColor : kind[i] == 3 ? addedColor : lostColor;
      color[0] = uint8_t(c.x * 255); color[1] = uint8_t(c.y * 255); color[2] = uint8_t(c.z * 255);
    }
  }
  if (!texture_) glGenTextures(1, &texture_);
  glBindTexture(GL_TEXTURE_2D, texture_);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
  GLint alignment = 4;
  glGetIntegerv(GL_UNPACK_ALIGNMENT, &alignment);
  glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
  glTexImage2D(GL_TEXTURE_2D, 0, GL_RGB8, d.x, d.y, 0, GL_RGB, GL_UNSIGNED_BYTE, rgb.data());
  glPixelStorei(GL_UNPACK_ALIGNMENT, alignment);
  glBindTexture(GL_TEXTURE_2D, 0);
  dirty_ = false;
}
void BasinView::drawSlice() {
  const auto d = series_->dimensions;
  dirty_ |= ImGui::SliderInt("Native slice k", &slice_, 0, d.z - 1);
  ImGui::Checkbox("Pin slice", &pinned_);
  ImGui::SameLine();
  dirty_ |= ImGui::Checkbox("Contours", &contours_);
  ImGui::TextUnformatted(series_->sequence == ResearchSequence::Ct ? "Original signal (HU)" : "Original MR signal");
  ImGui::PushItemWidth(120);
  dirty_ |= ImGui::InputFloat("Low", &low_);
  ImGui::SameLine();
  dirty_ |= ImGui::InputFloat("High", &high_);
  ImGui::PopItemWidth();
  if (!(std::isfinite(low_) && std::isfinite(high_) && low_ < high_))
    ImGui::TextWrapped("Set finite display limits with Low < High.");
  ImGui::InputInt2("Seed x, y at k", &seedInput_.x);
  ImGui::BeginDisabled(contourMode_ || !navigation_ || partition_->constantField);
  if (ImGui::Button(markMode_ == Mark::None ? "Select from coordinates" : "Mark from coordinates")) {
    const auto r = navigation_->ownerAt({seedInput_, slice_});
    if (markMode_ != Mark::None) setLeakMark({seedInput_, slice_});
    else if (r) selectRegion(*r);
    else decision_ = "Seed outside the analysis box; selection unchanged.";
  }
  ImGui::EndDisabled();
  const auto avail = ImGui::GetContentRegionAvail();
  const auto aspect = glm::length(glm::vec3(series_->voxelToPatient[0])) * d.x /
                      (glm::length(glm::vec3(series_->voxelToPatient[1])) * d.y);
  const float width = std::max(1.f, std::min(avail.x, std::max(80.f, avail.y - 24) * aspect));
  const ImVec2 size{width, width / aspect};
  if (dirty_) uploadSlice();
  ImGui::Image(static_cast<ImTextureID>(texture_), size);
  const auto rect = ImGui::GetItemRectMin();
  const auto pixel = [&](glm::ivec2 p) {
    return ImVec2{rect.x + size.x * p.x / d.x, rect.y + size.y * p.y / d.y};
  };
  if (slice_ >= roi_.low.z && slice_ < roi_.high.z)
    ImGui::GetWindowDrawList()->AddRect(pixel(glm::ivec2(roi_.low)), pixel(glm::ivec2(roi_.high)), IM_COL32(255, 255, 255, 190));
  const auto drawMark = [&](const std::optional<glm::ivec3> &mark, const char *symbol, ImU32 color) {
    if (!mark || mark->z != slice_) return;
    auto pos = pixel(glm::ivec2(*mark));
    pos.x += size.x / (2 * d.x); pos.y += size.y / (2 * d.y);
    auto *draw = ImGui::GetWindowDrawList();
    draw->AddCircle(pos, 5.f, color, 0, 2.f);
    draw->AddText({pos.x + 7.f, pos.y - 7.f}, color, symbol);
  };
  drawMark(positive_, "+", IM_COL32(100, 245, 245, 255));
  drawMark(negative_, "-", IM_COL32(255, 200, 80, 255));
  if (ImGui::IsItemHovered()) {
    const auto mouse = ImGui::GetIO().MousePos;
    const int x = std::clamp(int((mouse.x - rect.x) / size.x * d.x), 0, d.x - 1);
    const int y = std::clamp(int((mouse.y - rect.y) / size.y * d.y), 0, d.y - 1);
    const auto id = (std::size_t(slice_) * d.y + y) * d.x + x;
    const auto p = series_->voxelToPatient * glm::vec4(x, y, slice_, 1);
    ImGui::SetTooltip("(%d, %d, %d) | %.6g\nPatient: (%.2f, %.2f, %.2f) mm", x, y, slice_,
                     double(series_->original[id]), p.x, p.y, p.z);
    if (contourMode_ && ImGui::IsItemClicked()) {
      const auto local = glm::ivec3(x,y,slice_) - roi_.low;
      if (glm::all(glm::greaterThanEqual(local,glm::ivec3(0))) && glm::all(glm::lessThan(local,roi_.high-roi_.low))) {
        int row = sampleArc_.at(renderVolume_.index(local));
        if (row >= 0) { seedInput_ = {x,y}; contourRow_ = row; contourDirty_ = dirty_ = true; }
      }
    } else if (!contourMode_ && navigation_ && ImGui::IsItemClicked()) {
      seedInput_ = {x, y};
      if (markMode_ != Mark::None) setLeakMark({x, y, slice_});
      else if (const auto r = navigation_->ownerAt({x, y, slice_})) selectRegion(*r);
      else decision_ = "No selectable basin at that point; selection unchanged.";
    }
  }
}
void BasinView::drawGraph() {
  if (!partition_) return;
  const auto &p = *partition_;
  if (p.constantField) { ImGui::TextWrapped("Constant edge field: no boundary evidence."); return; }
  ImGui::Text("%zu basins | %zu contacts", p.regions.size(), p.contacts.size());
  ImGui::Text("q = %.2f | threshold = %.5g %s", p.q, p.threshold,
              series_->sequence == ResearchSequence::Ct ? "HU/mm" : "normalized signal/mm");
  if (p.zeroPercentileRange) ImGui::TextWrapped("Zero percentile range: simplification bypassed.");
  ImGui::InputInt("Basin index", &regionInput_);
  ImGui::BeginDisabled(regionInput_ < 0 || std::size_t(regionInput_) >= p.regions.size());
  if (ImGui::Button("Select basin")) selectRegion(static_cast<unsigned>(regionInput_));
  ImGui::EndDisabled();
  if (navigation_->selection().empty()) { ImGui::TextWrapped("Click an interior in the source slice or select a basin index."); return; }
  ImGui::SeparatorText("Selection and spatial adjacency");
  ImGui::TextColored(focusColor, "Cyan: selected support (%zu basins)", navigation_->selection().size());
  ImGui::BeginDisabled(pinned_);
  if (ImGui::Button("Go to selection slice")) goTo(navigation_->selectionSlice());
  ImGui::EndDisabled();
  if (navigation_->selection().size() > 1 && ImGui::Button("Undo last addition")) {
    leakSweep_.reset(); beforeLeakSlice_.reset();
    navigation_->undoAddition(); dirty_ = materialDirty_ = true; decision_.clear();
    reviewed_.clear(); conflict_.clear(); exportStatus_.clear();
  }
  if (const auto edge = navigation_->candidate()) {
    const auto &e = p.contacts[*edge];
    ImGui::TextColored(neighborColor, "Amber: proposed basin %u", *navigation_->neighbor());
    ImGui::Text("Contact slice k=%d | area %.2f mm2", e.bestSourceSlice, e.areaMm2);
    ImGui::TextWrapped("Compare keeping the selection with adding the outlined neighbor.");
    const bool blocked = vetoed(navigation_->neighbor());
    if (blocked) ImGui::TextWrapped("Cannot add: the proposal includes the negative mark.");
    ImGui::BeginDisabled(blocked);
    if (ImGui::Button("Add neighbor")) {
      leakSweep_.reset(); beforeLeakSlice_.reset();
      showComparison_ = false;
      navigation_->accept(); dirty_ = materialDirty_ = true;
      reviewed_.clear(); conflict_.clear(); exportStatus_.clear();
      decision_ = "Neighbor added to the provisional selection.";
    }
    ImGui::EndDisabled();
    ImGui::SameLine();
    if (ImGui::Button("Keep selection")) { navigation_->dismiss(); dirty_ = true; decision_ = "Neighbor not added."; }
    if (ImGui::Button("Boundary not distinguishable")) { navigation_->dismiss(); dirty_ = true; decision_ = "Boundary marked not distinguishable for this preview."; }
  }
  if (!decision_.empty()) ImGui::TextWrapped("%s", decision_.c_str());
  // Each active basin is a node; its cross-selection contacts are represented
  // as labeled edges. The neighbor button traverses the graph without merging.
  const auto selected = navigation_->selection();
  for (const unsigned r : selected) {
    ImGui::PushID(static_cast<int>(r));
    const auto &region = p.regions[r];
    ImGui::Separator();
    ImGui::Text("Basin %u | %.2f mm3", r, region.volumeMm3);
    ImGui::Text("Minimum source ID: %u | g=%.5g", region.minimumSourceId, region.minimumValue);
    for (const auto i : navigation_->contacts(r)) {
      const auto &e = p.contacts[i];
      const auto n = e.a == r ? e.b : e.a;
      if (navigation_->selected(n)) continue;
      ImGui::PushID(static_cast<int>(i));
      if (ImGui::SmallButton(("Contact -> " + std::to_string(n)).c_str())) {
        leakSweep_.reset(); beforeLeakSlice_.reset();
        showComparison_ = false;
        navigation_->previewContact(i); decision_.clear(); goTo(e.bestSourceSlice);
      }
      ImGui::SameLine();
      if (ImGui::SmallButton(("Select " + std::to_string(n)).c_str())) selectRegion(n);
      ImGui::PopID();
    }
    ImGui::PopID();
  }
}
bool BasinView::frame(bool embedded) {
  receiveLeakSweep();
  if (pending_.valid() && pending_.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
    try {
      partition_.emplace(pending_.get()); navigation_.emplace(*partition_);
      materials_.basinGroups.assign(partition_->regions.size(), 0);
      if (!renderer_) {
        renderVolume_ = researchAnalysisBox(*series_, roi_, normalization_);
        auto renderer = std::make_unique<VolumeRenderer>();
        renderer->upload(renderVolume_);
        renderer_ = std::move(renderer);
      }
      updateGraphComparison();
    }
    catch (const std::exception &e) { navigation_.reset(); partition_.reset(); error_ = e.what(); }
    dirty_ = true;
  }
  const auto *viewport = ImGui::GetMainViewport();
  ImGui::SetNextWindowPos(viewport->WorkPos);
  ImGui::SetNextWindowSize(viewport->WorkSize);
  ImGui::Begin("Basin research viewer", nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoSavedSettings);
  if (embedded && ImGui::Button("Back to CT viewer")) {
    ImGui::End();
    return true;
  }
  if (contourJob_.valid() && contourJob_.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
    try {
      contour_ = contourJob_.get();
      arcOrder_.clear();
      for (unsigned i = 0; i < contour_.nodes.size(); ++i)
        if (contour_.nodes[i].interval == GraphNode::superarcRegionInterval && !contour_.nodes[i].members.empty()) arcOrder_.push_back(i);
      std::stable_sort(arcOrder_.begin(), arcOrder_.end(), [&](unsigned a, unsigned b) {
        return contour_.nodes[a].members.size() > contour_.nodes[b].members.size();
      });
      graphPositions_ = graphLayout2D(contour_);
      const auto dims = roi_.high-roi_.low;
      sampleArc_.assign(std::size_t(dims.x)*dims.y*dims.z,-1);
      for (unsigned row=0; row<arcOrder_.size(); ++row) for (unsigned id : contour_.nodes[arcOrder_[row]].members) sampleArc_.at(id)=int(row);
      contourMode_ = !arcOrder_.empty(); contourDirty_ = true; contextMode_ = 1;
      if (!contourMode_) error_ = "No contour superarc has native support.";
    } catch (const std::exception &e) { error_ = e.what(); }
  }
  ImGui::BeginDisabled(contourJob_.valid());
  if (ImGui::Combo("Topology algorithm", &algorithm_, "Contour tree (PL)\0Merge tree\0Split tree\0Reeb graph\0")) {
    arcOrder_.clear(); contourMode_ = false; pinnedArc_ = -1; contourRow_ = 0; materialDirty_ = true; dirty_ = true;
  }
  ImGui::EndDisabled();
  if (arcOrder_.empty()) {
    ImGui::BeginDisabled(contourJob_.valid() || !ready());
    if (ImGui::Button(contourJob_.valid() ? "Building contour tree..." : "Compute graph")) {
      auto series = series_; auto box = roi_; auto norm = normalization_;
      contourJob_ = std::async(std::launch::async, [series, box, norm, algorithm=algorithm_] { auto volume = researchAnalysisBox(*series, box, norm); if (algorithm == 0) return volumeContourTreePL(volume); if (algorithm == 3) return volumeReebGraph(volume); return volumeMergeTree(volume,algorithm == 2); });
    }
    ImGui::EndDisabled();
  } else if (ImGui::Checkbox("Explore graph (off: basin tools)", &contourMode_)) { dirty_ = contourDirty_ = materialDirty_ = true; }
  if (contourMode_) {
    contourDirty_ |= ImGui::SliderInt("Superarc (largest support first)", &contourRow_, 0, int(arcOrder_.size())-1);
    ImGui::Text("Arc %u | %zu native samples | %s", arcOrder_[contourRow_], contour_.nodes[arcOrder_[contourRow_]].members.size(), series_->sequence == ResearchSequence::Ct ? "HU" : "normalized MR signal");
    if (!renderer_) { renderVolume_ = researchAnalysisBox(*series_, roi_, normalization_); renderer_ = std::make_unique<VolumeRenderer>(); renderer_->upload(renderVolume_); }
    if (ImGui::Button("Keep arc as cyan material")) { pinnedArc_ = int(arcOrder_[contourRow_]); contourDirty_ = true; }
    if (pinnedArc_ >= 0) { ImGui::SameLine(); if (ImGui::Button("Clear cyan material")) { pinnedArc_ = -1; contourDirty_ = true; } }
    if (!embedded || !graphSupport_ || graphSupport_->method == "Series superarc") {
      ImGui::SameLine();
      if (ImGui::Button("Compare selected arc with basin")) {
        const auto &members = contour_.nodes.at(arcOrder_.at(contourRow_)).members;
        auto seed = glm::ivec3(seedInput_,slice_)-roi_.low;
        if (!glm::all(glm::greaterThanEqual(seed,glm::ivec3(0))) || !glm::all(glm::lessThan(seed,renderVolume_.dimensions)) || sampleArc_[renderVolume_.index(seed)] != contourRow_) seed = renderVolume_.coordinates(members.front());
        GraphSupportSnapshot snapshot{seed+roi_.low,"Series superarc",std::vector<uint8_t>(renderVolume_.count)};
        for(auto i:members) snapshot.mask[i]=1;
        graphSupport_=std::move(snapshot); comparison_.clear(); disagreementSlice_.reset();
        contourMode_=false; materialDirty_=dirty_=true;
        if(partition_) updateGraphComparison(); else compute();
        ImGui::End(); return false;
      }
    }
    dirty_ |= contourDirty_;
    const auto available = ImGui::GetContentRegionAvail();
    ImGui::BeginChild("series-images", {available.x*.54f,0}, ImGuiChildFlags_Borders);
    ImGui::BeginChild("series-dvr",{0,available.y*.52f}); drawDvr(); ImGui::EndChild(); drawSlice(); ImGui::EndChild();
    ImGui::SameLine(); ImGui::BeginChild("series-tree",{0,0},ImGuiChildFlags_Borders);
    ImGui::TextUnformatted("Topology | click a superarc marker");
    const auto origin=ImGui::GetCursorScreenPos(), extent=ImGui::GetContentRegionAvail();
    auto pos=[&](unsigned i){ auto p=graphPositions_[i]; return ImVec2(origin.x+8+(extent.x-16)*(p.x+1)*.5f,origin.y+8+(extent.y-16)*(1-(p.y-renderVolume_.minimum)/std::max(.00001f,renderVolume_.maximum-renderVolume_.minimum))); };
    auto *draw=ImGui::GetWindowDrawList(); for(const auto &e:contour_.edges) draw->AddLine(pos(e.from),pos(e.to),IM_COL32(105,145,150,200));
    float best=144; int hit=-1; auto mouse=ImGui::GetMousePos();
    for(unsigned row=0;row<arcOrder_.size();++row){ auto p=pos(arcOrder_[row]);draw->AddCircleFilled(p,3,int(row)==contourRow_?IM_COL32(255,220,30,255):IM_COL32(70,190,175,255));float d=(mouse.x-p.x)*(mouse.x-p.x)+(mouse.y-p.y)*(mouse.y-p.y);if(d<best){best=d;hit=int(row);} }
    if(hit>=0 && ImGui::IsWindowHovered() && ImGui::IsMouseClicked(0)){ contourRow_=hit; contourDirty_=dirty_=true; if(!pinned_) slice_=roi_.low.z+renderVolume_.coordinates(contour_.nodes[arcOrder_[hit]].members.front()).z; }
    ImGui::EndChild(); ImGui::End(); return false;
  }
  ImGui::SeparatorText("3D minimum basins | research only");
  ImGui::Text("Native ROI: (%d,%d,%d) to (%d,%d,%d), upper exclusive", roi_.low.x, roi_.low.y, roi_.low.z,
              roi_.high.x, roi_.high.y, roi_.high.z);
  ImGui::BeginDisabled(!ready());
  ImGui::SetNextItemWidth(150);
  ImGui::Combo("Persistence fraction", &qIndex_, "0 (no simplification)\0" "0.02\0" "0.05\0" "0.10\0");
  ImGui::SameLine();
  if (ImGui::Button("Compute basins")) compute();
  ImGui::EndDisabled();
  if (pending_.valid()) ImGui::TextUnformatted("Computing physical gradient and TTK partition...");
  if (!error_.empty()) ImGui::TextWrapped("%s", error_.c_str());
  const auto avail = ImGui::GetContentRegionAvail();
  const bool stack = avail.x < 720;
  ImGui::BeginChild("source", {stack ? 0.f : avail.x * .56f, stack ? avail.y * .58f : 0.f}, ImGuiChildFlags_Borders);
  if (ImGui::BeginTabBar("Basin image modes")) {
    if (ImGui::BeginTabItem("Original slice", nullptr, showLeakCut_ ? ImGuiTabItemFlags_SetSelected : 0)) { drawSlice(); ImGui::EndTabItem(); }
    showLeakCut_ = false;
    if (ImGui::BeginTabItem("Volume (DVR)")) { drawDvr(); ImGui::EndTabItem(); }
    ImGui::EndTabBar();
  }
  ImGui::EndChild();
  if (!stack) ImGui::SameLine();
  ImGui::BeginChild("adjacency", {0, 0}, ImGuiChildFlags_Borders);
  drawGraphComparison();
  drawLeakInspector();
  drawMaterials();
  drawGraph();
  ImGui::EndChild();
  ImGui::End();
  return false;
}
} // namespace topology
