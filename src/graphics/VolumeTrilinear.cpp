#include "topology/graphics/VolumeRenderer.hpp"
#include "../medical/TrilinearExact.hpp"
#include <cmath>
#include <limits>

namespace topology {
namespace {
glm::vec2 enclosure(const TrilinearCriticalValue &value, float low, float high) {
  const auto compare = [&](float v) {
    return compareTrilinearCriticalValues(value, {detail::binary(v), 0, 0});
  };
  // Approximation only proposes an enclosure; exact comparisons certify it.
  // Native integer critical values usually finish with one comparison.
  const float candidate = float(value.a.convert_to<long double>() + value.b.convert_to<long double>()*
      std::sqrt(value.d.convert_to<long double>()));
  if (std::isfinite(candidate) && candidate >= low && candidate <= high) {
    const int sign = compare(candidate);
    if (!sign) return {candidate, candidate};
    if (sign > 0) {
      low = candidate;
      const float next = std::nextafter(candidate, high);
      if (compare(next) <= 0) return {candidate, next};
    } else {
      high = candidate;
      const float previous = std::nextafter(candidate, low);
      if (compare(previous) >= 0) return {previous, candidate};
    }
  }
  while (std::nextafter(low, std::numeric_limits<float>::infinity()) < high) {
    float middle = float((double(low) + double(high))*.5);
    if (middle <= low) middle = std::nextafter(low, high);
    if (middle >= high) middle = std::nextafter(high, low);
    const int sign = compare(middle);
    if (!sign) return {middle, middle};
    if (sign > 0) low = middle; else high = middle;
  }
  if (!compare(low)) return {low, low};
  if (!compare(high)) return {high, high};
  return {low, high};
}
} // namespace
void VolumeRenderer::topology(const TrilinearContourTree &tree,
    const TrilinearExploration &exploration, const BranchTransfer &transfer) {
  if (!tree.nativeSource || tree.complex.dimensions != dimensions_ || tree.nodes.empty() ||
      tree.vertexRegions.size() != tree.nativeSource->density.size())
    throw std::invalid_argument("Native trilinear tree does not match uploaded volume");
  constexpr std::size_t idLimit = 1u << 24;
  if (tree.nodes.size() >= idLimit || tree.arcs.size() >= idLimit ||
      exploration.hierarchy.branches.size() >= idLimit)
    throw std::length_error("Native GPU IDs exceed exact float storage; refusing rounded IDs");
  GLint textureLimit = 0, bufferLimit = 0;
  glGetIntegerv(GL_MAX_3D_TEXTURE_SIZE, &textureLimit);
  glGetIntegerv(GL_MAX_TEXTURE_BUFFER_SIZE, &bufferLimit);
  for (int axis = 0; axis < 3; ++axis) if (dimensions_[axis] > textureLimit)
    throw std::length_error("Native ownership exceeds GPU texture dimensions");
  if (2*tree.nodes.size() > std::size_t(bufferLimit) || tree.arcs.size() > std::size_t(bufferLimit))
    throw std::length_error("Native reduced tree exceeds GPU buffer capacity");
  const auto range = std::minmax_element(tree.nativeSource->density.begin(), tree.nativeSource->density.end());
  std::vector<glm::vec4> nodes;
  nodes.reserve(2*tree.nodes.size());
  for (unsigned i = 0; i < tree.nodes.size(); ++i) {
    auto bounds = enclosure(tree.nodes[i].value, *range.first, *range.second);
    const float normal = std::numeric_limits<float>::min();
    if (bounds.x != 0 && std::abs(bounds.x) < normal) bounds.x = bounds.x > 0 ? 0 : -normal;
    if (bounds.y != 0 && std::abs(bounds.y) < normal) bounds.y = bounds.y > 0 ? normal : 0;
    nodes.emplace_back(tree.lookupParent.at(i), tree.lookupDepth.at(i),
        i == 0 ? -1.f : float(tree.lookupParentArc.at(i)), bounds.x);
    nodes.emplace_back(exploration.hierarchy.nodeBranch.at(i), bounds.y, 0, 0);
  }
  std::vector<glm::vec4> arcs;
  for (unsigned i = 0; i < tree.arcs.size(); ++i)
    arcs.emplace_back(tree.arcs[i].from, tree.arcs[i].to, exploration.hierarchy.arcBranch.at(i), 0);
  if (arcs.empty()) arcs.emplace_back(0); // OpenGL buffer textures require storage.
  for (int i = 0; i < 2; ++i) {
    const auto &data = i ? arcs : nodes;
    glBindBuffer(GL_TEXTURE_BUFFER, topologyBuffers_[i + 2]);
    glBufferData(GL_TEXTURE_BUFFER, data.size()*sizeof(glm::vec4), data.data(), GL_STATIC_DRAW);
    glActiveTexture(GL_TEXTURE10 + i);
    glBindTexture(GL_TEXTURE_BUFFER, topologyTextures_[i + 4]);
    glTexBuffer(GL_TEXTURE_BUFFER, GL_RGBA32F, topologyBuffers_[i + 2]);
  }
  std::vector<glm::vec3> endpoints;
  endpoints.reserve(tree.vertexRegions.size());
  for (std::size_t id = 0; id < tree.vertexRegions.size(); ++id) {
    const auto &region = tree.vertexRegions[id];
    if (std::fpclassify(tree.nativeSource->density[id]) == FP_SUBNORMAL)
      throw std::invalid_argument("Native GPU HU contains unsupported subnormal values; exact CPU remains available");
    const float branch = float(exploration.hierarchy.owner(region));
    if (region.kind == ContourRegion::Kind::Node) endpoints.emplace_back(region.index, region.index, branch);
    else if (region.kind == ContourRegion::Kind::Arc) {
      const auto &arc = tree.arcs.at(region.index);
      endpoints.emplace_back(arc.from, arc.to, branch);
    } else throw std::logic_error("Native GPU ownership contains an outside vertex");
  }
  glActiveTexture(GL_TEXTURE5);
  glBindTexture(GL_TEXTURE_3D, topologyTextures_[0]);
  glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
  glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
  glTexImage3D(GL_TEXTURE_3D, 0, GL_RGB32F, dimensions_.x, dimensions_.y, dimensions_.z,
      0, GL_RGB, GL_FLOAT, endpoints.data());
  if (glGetError() != GL_NO_ERROR) throw std::runtime_error("Cannot allocate native trilinear GPU ownership");
  trilinearTree_ = &tree;
  trilinearExploration_ = &exploration;
  branchCount_ = int(exploration.hierarchy.branches.size());
  branchTransfer(exploration, transfer);
  topologyEnabled_ = true;
  selectedBranch_ = -1;
}
void VolumeRenderer::branchTransfer(const TrilinearExploration &exploration, const BranchTransfer &transfer) {
  if (!trilinearTree_ || &exploration != trilinearExploration_)
    throw std::invalid_argument("Native branch transfer requires the uploaded hierarchy");
  uploadBranchTransfer(exploration.hierarchy, transfer, [&](unsigned node) {
    const auto &value = trilinearTree_->nodes.at(node).value;
    return float(value.a.convert_to<long double>() + value.b.convert_to<long double>()*
        std::sqrt(value.d.convert_to<long double>())); // Reporting only, not a predicate.
  });
  trilinearTransfer_ = &transfer;
}
int VolumeRenderer::cpuTrilinearPick(glm::vec2 uv, Viewport viewport, const Camera &camera,
    float center, float width, float opacity, int slice, const VolumeRenderSettings &settings) const {
  if (slice >= 0) {
    auto p = uv - .5f;
    const float aspect = float(viewport.width)/viewport.height/sliceAspect_;
    if (aspect > 1) p.x *= aspect; else p.y /= aspect;
    p += .5f;
    const glm::dvec3 position(p.x*dimensions_.x - .5, p.y*dimensions_.y - .5, slice);
    const auto material = trilinearMaterialSample(*trilinearTree_, *trilinearExploration_,
        *trilinearTransfer_, globalTransfer_, position, center, width);
    return material.representative;
  }
  return cpuTrilinearRay(uv, viewport, camera, center, width, opacity, settings).firstBranch;
}
TrilinearRayResult VolumeRenderer::cpuTrilinearRay(glm::vec2 uv, Viewport viewport, const Camera &camera,
    float center, float width, float opacity, const VolumeRenderSettings &settings) const {
  const auto inverse = glm::inverse(camera.matrix(float(viewport.width)/viewport.height));
  const auto near = inverse*glm::vec4(uv*2.f - 1.f, -1, 1);
  const auto far = inverse*glm::vec4(uv*2.f - 1.f, 1, 1);
  const auto a = glm::dvec3(sceneToVoxel_*glm::vec4(glm::vec3(near)/near.w, 1));
  const auto b = glm::dvec3(sceneToVoxel_*glm::vec4(glm::vec3(far)/far.w, 1));
  TrilinearRaySettings ray;
  ray.centerHu = center; ray.widthHu = width; ray.opacityScale = opacity;
  ray.stepMm = minimumSpacing_*std::clamp(settings.stepVoxels, .1f, 1.f);
  ray.selectedBranch = selectedBranch_;
  ray.contextOpacity = std::clamp(settings.contextOpacity, 0.f, 1.f);
  ray.revealFocus = settings.revealFocus;
  ray.focusTransmittance = std::clamp(settings.focusTransmittance, .05f, .95f);
  ray.band = queryBand_; ray.bandCenterHu = queryThreshold_; ray.bandWidthHu = queryBandWidth_;
  if (settings.jitter) {
    const auto fract = [](float v) { return v - std::floor(v); };
    ray.phase = fract(52.9829189f*fract(glm::dot(pickPixel_, glm::vec2(.06711056f, .00583715f))));
  }
  return trilinearRay(*trilinearTree_, *trilinearExploration_, *trilinearTransfer_,
      globalTransfer_, a, b - a, ray);
}
} // namespace topology
