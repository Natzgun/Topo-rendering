#include "topology/medical/TrilinearRay.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace topology {
namespace {
void window(double center, double width) {
  if (!std::isfinite(center) || !std::isfinite(width) || width <= 0)
    throw std::invalid_argument("Trilinear TF requires finite HU center and positive window");
}
bool finite(glm::dvec3 v) {
  return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
}
} // namespace
TrilinearMaterialSample trilinearMaterialSample(const TrilinearContourTree &tree,
    const TrilinearExploration &exploration, const BranchTransfer &transfer,
    const TransferFunction &global, glm::dvec3 position, double center, double width,
    const TrilinearCancellation *cancellation) {
  window(center, width);
  if (exploration.hierarchy.nodeBranch.size() != tree.nodes.size() ||
      exploration.hierarchy.arcBranch.size() != tree.arcs.size())
    throw std::invalid_argument("Trilinear material requires the tree's branch hierarchy");
  const auto sample = trilinearProductionSample(tree, position);
  TrilinearMaterialSample result;
  result.region = sample.region;
  result.hu = sample.value;
  result.displayValue = sample.value.convert_to<double>();
  if (sample.region.kind == ContourRegion::Kind::Outside) return result;
  result.branch = exploration.hierarchy.owner(sample.region);
  result.representative = transfer.representative.at(result.branch);
  result.transferSource = transfer.source(result.branch, exploration.hierarchy);
  const auto &tf = result.transferSource < 0 ? global : *transfer.overrides.at(result.transferSource);
  const long double hu = sample.value.convert_to<long double>();
  if (cancellation) {
    if (&cancellation->hierarchy() != &exploration.hierarchy || !tree.nativeSource)
      throw std::invalid_argument("Cancellation state belongs to a different hierarchy");
    const auto patient = glm::dmat4(tree.nativeSource->voxelToPatient)*glm::dvec4(position, 1);
    const auto transformed = cancellation->sample(result.branch, glm::dvec3(patient), result.displayValue);
    result.displayValue = transformed.value;
    result.cancellationBlend = transformed.blend;
    result.cancellationTube = transformed.tube;
  }
  result.optical = tf.sampleScalar(cancellation ? result.displayValue : hu, float(center), float(width));
  for (int i = 0; i < 4; ++i) if (!std::isfinite(result.optical[i]) || result.optical[i] < 0)
    throw std::invalid_argument("Trilinear TF requires finite nonnegative RGB and extinction");
  return result;
}
TrilinearRayResult trilinearRay(const TrilinearContourTree &tree,
    const TrilinearExploration &exploration, const BranchTransfer &transfer,
    const TransferFunction &global, glm::dvec3 origin, glm::dvec3 direction,
    const TrilinearRaySettings &s, const TrilinearBuildOptions &options) {
  window(s.centerHu, s.widthHu);
  if (s.selectedBranches && s.selectedBranches->size() != exploration.hierarchy.branches.size())
    throw std::invalid_argument("Ray branch selection size mismatch");
  const bool selection = s.selectedBranches
      ? std::any_of(s.selectedBranches->begin(), s.selectedBranches->end(), [](auto x) { return x != 0; })
      : s.selectedBranch >= 0;
  const auto focused = [&](const TrilinearMaterialSample &material) {
    return s.selectedBranches
        ? material.branch >= 0 && s.selectedBranches->at(material.branch) != 0
        : s.selectedBranch >= 0 && material.representative == s.selectedBranch;
  };
  const double norm = glm::length(direction);
  if (!tree.nativeSource || !finite(origin) || !finite(direction) || !std::isfinite(norm) || norm <= 0 ||
      !std::isfinite(s.stepMm) || s.stepMm <= 0 || !std::isfinite(s.opacityScale) || s.opacityScale < 0 ||
      !std::isfinite(s.pickAlpha) || s.pickAlpha < 0 || s.pickAlpha > 1 ||
      !std::isfinite(s.phase) || s.phase < 0 || s.phase > 1 ||
      !std::isfinite(s.contextOpacity) || s.contextOpacity < 0 || s.contextOpacity > 1 ||
      !std::isfinite(s.focusTransmittance) || s.focusTransmittance <= 0 || s.focusTransmittance > 1 ||
      !std::isfinite(s.bandCenterHu) || !std::isfinite(s.bandWidthHu) || s.bandWidthHu < 0)
    throw std::invalid_argument("Invalid trilinear ray/source or physical sampling settings");
  direction /= norm;
  const auto high = glm::dvec3(tree.nativeSource->dimensions - 1);
  double entry = 0, exit = std::numeric_limits<double>::infinity();
  for (int axis = 0; axis < 3; ++axis) {
    if (direction[axis] == 0) {
      if (origin[axis] < 0 || origin[axis] > high[axis]) return {};
    } else {
      const double a = -origin[axis]/direction[axis], b = (high[axis] - origin[axis])/direction[axis];
      entry = std::max(entry, std::min(a, b));
      exit = std::min(exit, std::max(a, b));
    }
  }
  TrilinearRayResult result;
  if (exit <= entry) return result;
  const double mmPerIndex = glm::length(glm::dmat3(tree.nativeSource->voxelToPatient)*direction);
  result.distanceMm = (exit - entry)*mmPerIndex;
  if (!std::isfinite(mmPerIndex) || mmPerIndex <= 0 || !std::isfinite(result.distanceMm))
    throw std::invalid_argument("Trilinear ray requires a valid physical transform");
  const double required = std::ceil(result.distanceMm/s.stepMm);
  if (!std::isfinite(required) || required >= double(std::numeric_limits<std::size_t>::max()) ||
      required > double(s.maxSamples))
    throw std::length_error("Trilinear ray exceeds sample budget; no silent step coarsening");
  const auto count = std::size_t(required);
  const auto sampleAt = [&](std::size_t i) {
    if (!(i % 64) && options.cancelled && options.cancelled()) throw TrilinearBuildCancelled();
    const double start = i*s.stepMm;
    const double ds = std::min(s.stepMm, result.distanceMm - start);
    const auto p = glm::clamp(origin + direction*(entry + (start + s.phase*ds)/mmPerIndex), glm::dvec3(0), high);
    auto material = trilinearMaterialSample(tree, exploration, transfer, global, p,
        s.centerHu, s.widthHu, s.cancellation);
    const bool focus = focused(material);
    if (s.band && std::abs((s.cancellation ? material.displayValue :
            material.hu.convert_to<long double>()) - s.bandCenterHu) <= s.bandWidthHu)
      material.optical.a = std::max(material.optical.a, .25f);
    if (selection && !focus) material.optical.a *= float(s.contextOpacity);
    return material;
  };
  double focusDistance = result.distanceMm + 1;
  if (s.revealFocus && selection) {
    double tau = 0;
    for (std::size_t i = 0; i < count; ++i) {
      const double ds = std::min(s.stepMm, result.distanceMm - i*s.stepMm);
      const auto material = sampleAt(i);
      if (focused(material) && material.optical.a > 0) {
        focusDistance = i*s.stepMm + s.phase*ds;
        result.foregroundScale = std::min(1., -std::log(s.focusTransmittance)/std::max(tau, 1e-8));
        break;
      }
      tau += material.optical.a*s.opacityScale*ds;
    }
  }
  for (std::size_t i = 0; i < count; ++i) {
    const double start = i*s.stepMm;
    const double ds = std::min(s.stepMm, result.distanceMm - start);
    const auto material = sampleAt(i);
    const double scale = start + s.phase*ds < focusDistance ? result.foregroundScale : 1;
    const double alpha = -std::expm1(-double(material.optical.a)*s.opacityScale*ds*scale);
    if (focused(material) && alpha > 0 &&
        result.firstFocusTransmittance < 0) result.firstFocusTransmittance = result.transmittance;
    if (result.firstBranch < 0 && alpha > 0 && alpha >= s.pickAlpha)
      result.firstBranch = material.representative;
    const auto rgb = glm::dvec3(material.optical);
    result.premultiplied += glm::dvec4(rgb*alpha, alpha)*result.transmittance;
    result.transmittance *= 1 - alpha;
    ++result.samples;
  }
  return result;
}
} // namespace topology
