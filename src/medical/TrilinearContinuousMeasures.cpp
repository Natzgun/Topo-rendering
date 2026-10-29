#include "topology/medical/TrilinearContinuousMeasures.hpp"
#include "TrilinearExact.hpp"
#include <algorithm>

namespace topology {
namespace {
using namespace detail;
struct Box { glm::ivec3 cell; glm::dvec3 low, high; unsigned depth = 0; };
Rational evaluate(const TrilinearCell &cell, glm::dvec3 p) {
  Rational value = 0;
  for (int i = 0; i < 8; ++i) {
    Rational weight = 1;
    for (int a = 0; a < 3; ++a)
      weight *= (i & (1 << a)) ? binary(p[a]) : Rational(1 - binary(p[a]));
    value += weight*binary(cell.value({i & 1, (i >> 1) & 1, (i >> 2) & 1}));
  }
  return value;
}
ExactRoot delta(const Rational &value, const ExactRoot &attachment) {
  const int sign = compare({value, 0, 0}, attachment);
  return {Rational(sign*(value - attachment.a)), Rational(-sign*attachment.b), attachment.d};
}
ExactRoot scaled(const ExactRoot &value, const Rational &weight) {
  return {Rational(value.a*weight), Rational(value.b*weight), value.d};
}
void add(ExactRoot &sum, const ExactRoot &value) {
  if (sum.d != value.d) throw std::logic_error("Hypervolume baselines use different radicals");
  sum.a += value.a; sum.b += value.b;
}
} // namespace
TrilinearContinuousMeasures trilinearContinuousMeasures(const TrilinearContourTree &tree,
    const TrilinearExploration &exploration, const MedicalVolume &source,
    const TrilinearMeasureLimits &limits) {
  if (source.dimensions != tree.complex.dimensions || source.density.size() != tree.vertexRegions.size() ||
      exploration.nativeBranch.size() != source.density.size() || limits.targetUnresolvedMm3 < 0)
    throw std::invalid_argument("Continuous measures require matching source and nonnegative tolerance");
  const TrilinearField field(source);
  for (int c = 0; c < 4; ++c)
    for (int r = 0; r < 4; ++r)
      if (!std::isfinite(source.voxelToPatient[c][r]))
        throw std::invalid_argument("Nonfinite patient affine");
  if (source.voxelToPatient[0][3] != 0 || source.voxelToPatient[1][3] != 0 ||
      source.voxelToPatient[2][3] != 0 || source.voxelToPatient[3][3] != 1)
    throw std::invalid_argument("Patient transform must be affine, not projective");
  if (tree.nativeSource && tree.nativeSource != &source)
    throw std::invalid_argument("Continuous measures require the unchanged borrowed source");
  for (std::size_t i = 0; !tree.nativeSource && i < source.density.size(); ++i)
    if (compare({binary(source.density[i]), 0, 0}, tree.complex.nodes[tree.complex.vertexNodes[i]].value) != 0)
      throw std::invalid_argument("Native HU changed after tree construction");
  Rational m[3][3];
  for (int c = 0; c < 3; ++c)
    for (int r = 0; r < 3; ++r) m[c][r] = binary(source.voxelToPatient[c][r]);
  const Rational jacobian = abs(Rational(m[0][0]*(m[1][1]*m[2][2] - m[1][2]*m[2][1]) -
      m[1][0]*(m[0][1]*m[2][2] - m[0][2]*m[2][1]) +
      m[2][0]*(m[0][1]*m[1][2] - m[0][2]*m[1][1])));
  if (jacobian == 0) throw std::invalid_argument("Singular patient affine");
  TrilinearContinuousMeasures result;
  const auto dims = source.dimensions;
  result.domainVolumeMm3 = jacobian*(dims.x - 1)*(dims.y - 1)*(dims.z - 1);
  result.unresolvedVolumeMm3 = result.domainVolumeMm3;
  result.branches.resize(exploration.measures.size());
  for (unsigned b = 0; b < result.branches.size(); ++b) {
    const auto &attachment = tree.nodes[exploration.hierarchy.branches[b].saddle].value;
    result.branches[b].ownHypervolume.lower.d = attachment.d;
    result.branches[b].subtreeHypervolume.lower.d = attachment.d;
  }
  std::vector<Box> pending;
  const auto cellDims = dims - 1;
  const std::size_t cellCount = std::size_t(cellDims.x)*cellDims.y*cellDims.z;
  std::size_t nextCell = cellCount;
  std::size_t updates = 0;
  while ((!pending.empty() || nextCell) && result.visitedBoxes < limits.maxBoxes &&
         result.unresolvedVolumeMm3 > limits.targetUnresolvedMm3) {
    if (pending.empty()) {
      const auto id = --nextCell; // Preserve the previous reference traversal order.
      const glm::ivec3 cell(id % cellDims.x, (id / cellDims.x) % cellDims.y,
                           id / (std::size_t(cellDims.x)*cellDims.y));
      pending.push_back({cell, {0, 0, 0}, {1, 1, 1}, 0});
    }
    const Box box = pending.back(); pending.pop_back(); ++result.visitedBoxes;
    const auto cell = field.cell(box.cell);
    std::array<Rational, 8> values;
    Rational mean = 0, volume = jacobian;
    for (int a = 0; a < 3; ++a) volume *= binary(box.high[a]) - binary(box.low[a]);
    for (int i = 0; i < 8; ++i) {
      glm::dvec3 p;
      for (int a = 0; a < 3; ++a) p[a] = (i & (1 << a)) ? box.high[a] : box.low[a];
      values[i] = evaluate(cell, p); mean += values[i]/8;
    }
    const auto range = std::minmax_element(values.begin(), values.end());
    bool crossing;
    if (tree.nativeSource) {
      const auto event = std::upper_bound(tree.nodes.begin(), tree.nodes.end(),
          ExactRoot{*range.first, 0, 0}, [](const auto &a, const auto &node) { return compare(a, node.value) < 0; });
      crossing = event != tree.nodes.end() && compare(event->value, {*range.second, 0, 0}) < 0;
    } else {
      const auto event = std::upper_bound(tree.complex.heights.begin(), tree.complex.heights.end(),
          ExactRoot{*range.first, 0, 0}, [](const auto &a, const auto &b) { return compare(a, b) < 0; });
      crossing = event != tree.complex.heights.end() && compare(*event, {*range.second, 0, 0}) < 0;
    }
    if (crossing) {
      if (box.depth < limits.maxDepth) {
        const unsigned axis = box.depth % 3;
        const double mid = (box.low[axis] + box.high[axis])/2;
        if (mid > box.low[axis] && mid < box.high[axis]) {
          Box a = box, b = box; a.high[axis] = mid; b.low[axis] = mid;
          ++a.depth; ++b.depth; pending.push_back(a); pending.push_back(b);
        }
      }
      continue;
    }
    if (result.pointQueries >= limits.maxPointQueries) continue;
    const auto localCenter = (box.low + box.high)/2.;
    const auto position = glm::dvec3(box.cell) + localCenter;
    bool representable = true;
    for (int a = 0; a < 3; ++a)
      representable &= binary(position[a]) - box.cell[a] == binary(localCenter[a]) &&
                       localCenter[a] > box.low[a] && localCenter[a] < box.high[a];
    if (!representable) continue; // Never round a classification point onto a boundary.
    const auto sample = trilinearTreeSample(tree, field, position);
    ++result.pointQueries;
    const unsigned owner = exploration.hierarchy.owner(sample.region);
    std::vector<unsigned> ancestors;
    for (int b = owner; b >= 0; b = exploration.hierarchy.branches[b].parent) ancestors.push_back(b);
    if (ancestors.size() > limits.maxAncestorUpdates - std::min(updates, limits.maxAncestorUpdates)) continue;
    updates += ancestors.size();
    for (unsigned b : ancestors) {
      auto &measure = result.branches[b];
      const auto hyper = scaled(delta(mean, tree.nodes[exploration.hierarchy.branches[b].saddle].value), volume);
      measure.subtreeVolume.lower += volume; add(measure.subtreeHypervolume.lower, hyper);
      if (b == owner) { measure.ownVolume.lower += volume; add(measure.ownHypervolume.lower, hyper); }
    }
    result.unresolvedVolumeMm3 -= volume;
  }
  for (unsigned b = 0; b < result.branches.size(); ++b) {
    auto &measure = result.branches[b];
    const auto &attachment = tree.nodes[exploration.hierarchy.branches[b].saddle].value;
    auto maximum = delta(tree.complex.cuts.front(), attachment);
    const auto other = delta(tree.complex.cuts.back(), attachment);
    if (compare(maximum, other) < 0) maximum = other;
    const auto uncertainty = scaled(maximum, result.unresolvedVolumeMm3);
    measure.ownVolume.upper = measure.ownVolume.lower + result.unresolvedVolumeMm3;
    measure.subtreeVolume.upper = measure.subtreeVolume.lower + result.unresolvedVolumeMm3;
    measure.ownHypervolume.upper = measure.ownHypervolume.lower;
    measure.subtreeHypervolume.upper = measure.subtreeHypervolume.lower;
    add(measure.ownHypervolume.upper, uncertainty); add(measure.subtreeHypervolume.upper, uncertainty);
  }
  result.converged = result.unresolvedVolumeMm3 <= limits.targetUnresolvedMm3;
  return result;
}
std::vector<unsigned> trilinearContinuousRepresentatives(const TrilinearExploration &exploration,
    const TrilinearContinuousMeasures &measures, TrilinearContinuousCriterion criterion,
    const TrilinearRational &threshold) {
  const auto n = exploration.hierarchy.branches.size();
  if (measures.branches.size() != n || threshold < 0)
    throw std::invalid_argument("Continuous simplification needs matching bounds and nonnegative threshold");
  std::vector<bool> keep(n);
  for (unsigned i = 0; i < n; ++i) {
    const auto &measure = measures.branches[i];
    switch (criterion) {
    case TrilinearContinuousCriterion::Volume: keep[i] = measure.subtreeVolume.upper >= threshold; break;
    case TrilinearContinuousCriterion::Hypervolume:
      keep[i] = compare(measure.subtreeHypervolume.upper, {threshold, 0, 0}) >= 0; break;
    default: throw std::invalid_argument("Unknown continuous branch criterion");
    }
    if (exploration.hierarchy.branches[i].parent < 0) keep[i] = true;
  }
  // Parents were created after children: significant/uncertain descendants must
  // not disappear just because an ancestor uses a different hypervolume baseline.
  for (unsigned i = 0; i < n; ++i)
    if (keep[i] && exploration.hierarchy.branches[i].parent >= 0)
      keep[exploration.hierarchy.branches[i].parent] = true;
  std::vector<unsigned> result(n);
  for (std::size_t i = n; i-- > 0;)
    result[i] = keep[i] ? unsigned(i) : result[exploration.hierarchy.branches[i].parent];
  return result;
}
} // namespace topology
