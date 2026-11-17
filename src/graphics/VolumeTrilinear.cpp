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
  if (cancellation_) cancellation(nullptr);
  branchSelectionActive_ = false;
  branchSelection_.clear();
  if (!tree.nativeSource || tree.complex.dimensions != dimensions_ || tree.nodes.empty() ||
      tree.vertexRegions.size() != tree.nativeSource->density.size())
    throw std::invalid_argument("Native trilinear tree does not match uploaded volume");
  constexpr std::size_t idLimit = 1u << 24;
  if (exploration.hierarchy.branches.size() >= idLimit)
    throw std::length_error("Native GPU IDs exceed exact float storage; refusing rounded IDs");
  GLint textureLimit = 0;
  glGetIntegerv(GL_MAX_3D_TEXTURE_SIZE, &textureLimit);
  for (int axis = 0; axis < 3; ++axis) if (dimensions_[axis] > textureLimit)
    throw std::length_error("Native ownership exceeds GPU texture dimensions");
  std::vector<float> owners;
  owners.reserve(tree.vertexRegions.size());
  for (std::size_t id = 0; id < tree.vertexRegions.size(); ++id) {
    const auto &region = tree.vertexRegions[id];
    if (std::fpclassify(tree.nativeSource->density[id]) == FP_SUBNORMAL)
      throw std::invalid_argument("Native GPU HU contains unsupported subnormal values; exact CPU remains available");
    const float branch = float(exploration.hierarchy.owner(region));
    if (region.kind == ContourRegion::Kind::Outside)
      throw std::logic_error("Native GPU ownership contains an outside vertex");
    owners.push_back(branch);
  }
  glActiveTexture(GL_TEXTURE5);
  glBindTexture(GL_TEXTURE_3D, topologyTextures_[0]);
  glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
  glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
  glTexImage3D(GL_TEXTURE_3D, 0, GL_R32F, dimensions_.x, dimensions_.y, dimensions_.z,
      0, GL_RED, GL_FLOAT, owners.data());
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
  const auto &density = trilinearTree_->nativeSource->density;
  const auto range = std::minmax_element(density.begin(), density.end());
  uploadBranchTransfer(exploration.hierarchy, transfer, [&](unsigned node) {
    auto bounds = enclosure(trilinearTree_->nodes.at(node).value, *range.first, *range.second);
    const float normal = std::numeric_limits<float>::min();
    if (bounds.x != 0 && std::abs(bounds.x) < normal) bounds.x = bounds.x > 0 ? 0 : -normal;
    if (bounds.y != 0 && std::abs(bounds.y) < normal) bounds.y = bounds.y > 0 ? normal : 0;
    // Store a certified residual floor above the coarse lower bound for FP64 refinement,
    // without adding GPU records or changing the exact tree/cache.
    float residual = 0;
    if (bounds.x != bounds.y) {
      auto value = trilinearTree_->nodes.at(node).value;
      value.a -= detail::binary(bounds.x);
      residual = enclosure(value, 0, std::nextafter(bounds.y - bounds.x,
          std::numeric_limits<float>::infinity())).x;
      if (residual < normal) residual = 0;
    }
    return glm::vec3(bounds, residual);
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
        *trilinearTransfer_, globalTransfer_, position, center, width, cancellation_.get());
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
  ray.selectedBranches = branchSelectionActive_ ? &branchSelection_ : nullptr;
  ray.contextOpacity = std::clamp(settings.contextOpacity, 0.f, 1.f);
  ray.revealFocus = settings.revealFocus;
  ray.focusTransmittance = std::clamp(settings.focusTransmittance, .05f, .95f);
  ray.band = queryBand_; ray.bandCenterHu = queryThreshold_; ray.bandWidthHu = queryBandWidth_;
  ray.cancellation = cancellation_.get();
  if (settings.jitter) {
    const auto fract = [](float v) { return v - std::floor(v); };
    ray.phase = fract(52.9829189f*fract(glm::dot(pickPixel_, glm::vec2(.06711056f, .00583715f))));
  }
  return trilinearRay(*trilinearTree_, *trilinearExploration_, *trilinearTransfer_,
      globalTransfer_, a, b - a, ray);
}
void VolumeRenderer::cancellation(const TrilinearCancellation *state) {
  if (state && (!trilinearExploration_ || &state->hierarchy() != &trilinearExploration_->hierarchy))
    throw std::invalid_argument("Cancellation upload requires the current trilinear hierarchy");
  auto snapshot = state ? std::make_unique<TrilinearCancellation>(*state) : nullptr;
  std::vector<glm::vec4> data;
  const auto scalar = [](double v) {
    const float f = float(v);
    if (!std::isfinite(f) || (v != 0 && std::abs(f) < std::numeric_limits<float>::min()))
      throw std::invalid_argument("Cancellation value is not representable on GPU");
    return f;
  };
  if (state) {
    const auto &transforms = state->transforms();
    const auto &tubes = state->tubes();
    const auto &density = trilinearTree_->nativeSource->density;
    const auto range = std::minmax_element(density.begin(), density.end());
    for (const auto &t : transforms)
      for (float hu : {*range.first, *range.second}) {
        const float product = scalar(t.scale)*hu;
        if (!std::isfinite(product) || !std::isfinite(product + scalar(t.bias)))
          throw std::invalid_argument("Cancellation scalar range overflows GPU arithmetic");
      }
    // Branch records, contiguous per-zone tube headers, then variable-size
    // scalar-indexed point tables. No identifier is linearly interpolated.
    data.resize(transforms.size() + tubes.size());
    std::vector<std::vector<unsigned>> zoneTubes(transforms.size());
    for (unsigned id = 0; id < tubes.size(); ++id) zoneTubes[tubes[id].zone].push_back(id);
    std::size_t header = transforms.size();
    for (unsigned zone = 0; zone < transforms.size(); ++zone) {
      const auto first = header;
      for (unsigned id : zoneTubes[zone]) {
        const auto &tube = tubes[id];
        data[header++] = {float(data.size()), float(tube.points.size()), scalar(tube.sigma), float(id)};
        float previous = -std::numeric_limits<float>::infinity();
        for (const auto &p : tube.points) {
          const float key = scalar(p.value);
          if (key <= previous || (std::isfinite(previous) && !std::isfinite(key - previous)))
            throw std::invalid_argument("Cancellation scalar keys collapse on GPU");
          previous = key;
          data.push_back({scalar(p.positionMm.x), scalar(p.positionMm.y), scalar(p.positionMm.z), scalar(p.radiusMm)});
          data.push_back({key, scalar(p.replacement), 0, 0});
        }
      }
      data[zone] = {scalar(transforms[zone].scale), scalar(transforms[zone].bias),
                    float(first), float(header - first)};
    }
  } else data.emplace_back(0);
  GLint limit = 0;
  glGetIntegerv(GL_MAX_TEXTURE_BUFFER_SIZE, &limit);
  if (data.size() >= (1u << 24) || data.size() > std::size_t(limit))
    throw std::length_error("Cancellation tables exceed exact GPU indexing or buffer capacity");
  GLuint buffer = 0, texture = 0;
  glGenBuffers(1, &buffer); glGenTextures(1, &texture);
  glBindBuffer(GL_TEXTURE_BUFFER, buffer);
  glBufferData(GL_TEXTURE_BUFFER, data.size()*sizeof(glm::vec4), data.data(), GL_DYNAMIC_DRAW);
  glActiveTexture(GL_TEXTURE6);
  glBindTexture(GL_TEXTURE_BUFFER, texture);
  glTexBuffer(GL_TEXTURE_BUFFER, GL_RGBA32F, buffer);
  glActiveTexture(GL_TEXTURE0);
  if (glGetError() != GL_NO_ERROR) {
    glDeleteBuffers(1, &buffer); glDeleteTextures(1, &texture);
    throw std::runtime_error("Cannot upload cancellation tables");
  }
  glDeleteBuffers(1, &cancellationBuffer_); glDeleteTextures(1, &cancellationTexture_);
  cancellationBuffer_ = buffer; cancellationTexture_ = texture;
  cancellation_ = std::move(snapshot);
}
glm::vec4 VolumeRenderer::cancellationGpu(glm::vec3 position) {
  queryMode_ = 5;
  queryPosition_ = position;
  return query(Camera{}, 0, 1, 1, -1, {}, {0, 0, 1, 1});
}
} // namespace topology
