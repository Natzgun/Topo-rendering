#include "topology/medical/TrilinearCancellationPaths.hpp"
#include "TrilinearExact.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace topology {
namespace {
using detail::Rational;
bool finite(glm::dvec3 p) {
  return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z);
}
// Derivative of the exact trilinear polynomial restricted to a straight segment.
// Its quadratic Bernstein hull is a conservative positivity certificate.
bool monotone(const TrilinearField &field, glm::ivec3 low,
              glm::dvec3 from, glm::dvec3 to, int sign) {
  std::array<Rational, 3> a, delta;
  for (int j = 0; j < 3; ++j) {
    a[j] = detail::binary(from[j]) - low[j];
    delta[j] = detail::binary(to[j]) - detail::binary(from[j]);
    if (a[j] < 0 || a[j] > 1 || a[j] + delta[j] < 0 || a[j] + delta[j] > 1) return false;
  }
  const auto cell = field.cell(low);
  const auto derivative = [&](const Rational &t) {
    Rational result = 0;
    for (int i = 0; i < 8; ++i) for (int axis = 0; axis < 3; ++axis) {
      Rational weight = sign*((i & (1 << axis)) ? delta[axis] : -delta[axis]);
      for (int j = 0; j < 3; ++j) if (j != axis) {
        const Rational x = a[j] + t*delta[j];
        weight *= (i & (1 << j)) ? x : Rational(1 - x);
      }
      result += weight*detail::binary(cell.value({i & 1, (i >> 1) & 1, (i >> 2) & 1}));
    }
    return result;
  };
  const auto d0 = derivative(0), d2 = derivative(1);
  const Rational d1 = 2*derivative(Rational(1, 2)) - (d0 + d2)/2;
  return d0 >= 0 && d1 >= 0 && d2 >= 0 && d0 + d1 + d2 > 0;
}
struct Step {
  glm::dvec3 direction{0};
  glm::ivec3 cell{0};
  double length = 0, slope = 0;
};
std::vector<glm::ivec3> incidentCells(glm::dvec3 p, glm::ivec3 dimensions) {
  std::vector<glm::ivec3> cells;
  const glm::ivec3 floor(glm::floor(p));
  for (int z = 0; z < 2; ++z) for (int y = 0; y < 2; ++y) for (int x = 0; x < 2; ++x) {
    const auto low = floor - glm::ivec3(x, y, z);
    const auto q = p - glm::dvec3(low);
    if (glm::any(glm::lessThan(low, glm::ivec3(0))) ||
        glm::any(glm::greaterThanEqual(low, dimensions - 1)) ||
        glm::any(glm::lessThan(q, glm::dvec3(0))) ||
        glm::any(glm::greaterThan(q, glm::dvec3(1)))) continue;
    cells.push_back(low);
  }
  return cells;
}
double cellStep(glm::dvec3 p, glm::dvec3 dir, glm::ivec3 low, double maximum) {
  for (int j = 0; j < 3; ++j) {
    const double q = p[j] - low[j];
    if (dir[j] > 0) maximum = std::min(maximum, (1 - q)/dir[j]);
    else if (dir[j] < 0) maximum = std::min(maximum, -q/dir[j]);
  }
  return maximum;
}
} // namespace
TrilinearCancellationPaths trilinearCancellationPaths(const TrilinearContourTree &tree,
    const ContourBranches &h, unsigned branch, const TrilinearPathOptions &o) {
  if (!tree.nativeSource || branch >= h.branches.size() || h.branches[branch].parent < 0)
    throw std::invalid_argument("Cancellation paths require a non-root production branch");
  if (!std::isfinite(o.stepMm) || !std::isfinite(o.minimumStepMm) ||
      o.minimumStepMm <= 0 || o.stepMm <= o.minimumStepMm || !o.maxSteps || !o.maxQueries)
    throw std::invalid_argument("Invalid cancellation path discretization or budget");
  if (h.nodeBranch.size() != tree.nodes.size() || h.arcBranch.size() != tree.arcs.size())
    throw std::invalid_argument("Cancellation hierarchy does not match the production tree");
  const auto &source = *tree.nativeSource;
  const TrilinearField field(source);
  for (int j = 0; j < 4; ++j)
    if (!std::isfinite(source.voxelToPatient[3][j]) ||
        source.voxelToPatient[j][3] != (j == 3 ? 1 : 0))
      throw std::invalid_argument("Cancellation paths require an affine patient transform");
  const glm::dmat3 metricMap(source.voxelToPatient);
  const auto inverse = glm::inverse(metricMap);
  for (int j = 0; j < 3; ++j)
    if (!finite(metricMap[j]) || !finite(inverse[j]))
      throw std::invalid_argument("Cancellation paths require a finite nonsingular patient metric");
  const glm::dmat3 metric = glm::transpose(metricMap)*metricMap;
  TrilinearCancellationPaths result;
  const auto &b = h.branches[branch];
  const int sign = compareTrilinearCriticalValues(tree.nodes.at(b.extremum).value,
                                                  tree.nodes.at(b.saddle).value);
  if (!sign) throw std::invalid_argument("Cancellation branch has zero scalar extent");
  result.saddle = trilinearNodeLocations(tree, {b.saddle}, o.build).front();
  result.child.zone = branch; result.parent.zone = unsigned(b.parent);
  if (result.saddle.kind == TrilinearLocationKind::Unresolved) return result;
  const auto patient = [&](glm::dvec3 p) {
    return glm::dvec3(glm::dmat4(source.voxelToPatient)*glm::dvec4(p, 1));
  };
  const auto trace = [&](TrilinearCancellationPath &path) {
    auto p = result.saddle.indexPosition;
    auto original = *field.sample(p);
    path.points.push_back({p, patient(p), original});
    for (std::size_t iteration = 0; iteration < o.maxSteps; ++iteration) {
      o.build.checkpoint(TrilinearBuildStage::Cells, iteration, o.maxSteps);
      const auto cells = incidentCells(p, source.dimensions);
      std::vector<Step> candidates;
      for (const auto low : cells) {
        const auto gradient = double(sign)*field.cell(low).gradient(p - glm::dvec3(low));
        // Enumerate active coordinate faces to project the physical gradient
        // onto each feasible cell tangent cone, not onto index-space axes.
        for (unsigned free = 1; free < 8; ++free) {
          glm::dmat3 system(1);
          glm::dvec3 rhs(0);
          for (int j = 0; j < 3; ++j) if (free & (1u << j)) {
            rhs[j] = gradient[j];
            for (int k = 0; k < 3; ++k) if (free & (1u << k)) system[k][j] = metric[k][j];
          }
          auto dir = glm::inverse(system)*rhs;
          const double physicalLength = glm::length(metricMap*dir);
          if (!finite(dir) || !(physicalLength > 0)) continue;
          dir /= physicalLength;
          const double length = cellStep(p, dir, low, o.stepMm);
          const double slope = glm::dot(gradient, dir);
          if (length >= o.minimumStepMm && slope > 0) candidates.push_back({dir, low, length, slope});
        }
      }
      // A stationary saddle has zero gradient. Launch deterministically into
      // the requested zone; subsequent steps use projected steepest ascent.
      if (iteration == 0) for (const auto low : cells)
        for (int z = -1; z <= 1; ++z) for (int y = -1; y <= 1; ++y) for (int x = -1; x <= 1; ++x) {
          glm::dvec3 dir(x, y, z);
          const double norm = glm::length(metricMap*dir);
          if (!norm) continue;
          dir /= norm;
          const double length = cellStep(p, dir, low, o.stepMm*.01);
          if (length < o.minimumStepMm) continue;
          const auto q = glm::clamp(p + length*dir, glm::dvec3(low), glm::dvec3(low + 1));
          const double slope = sign*(*field.sample(q) - original)/length;
          if (slope > 0) candidates.push_back({dir, low, length, slope});
        }
      std::stable_sort(candidates.begin(), candidates.end(),
          [](const auto &a, const auto &b) { return a.slope > b.slope; });
      bool advanced = false, obstacle = false;
      for (const auto &candidate : candidates) {
        double length = candidate.length;
        while (length >= o.minimumStepMm) {
          if (result.queries == o.maxQueries) { path.stop = TrilinearPathStop::Budget; return; }
          auto q = p + length*candidate.direction;
          // Roundoff may land just past a face. Clamping is only to the cell
          // boundary approached by this step; monotonicity is tested afterward.
          q = glm::clamp(q, glm::dvec3(candidate.cell), glm::dvec3(candidate.cell + 1));
          ++result.queries;
          const auto sampled = trilinearProductionSample(tree, q);
          const double hu = sampled.value.convert_to<double>();
          const bool inside = sampled.region.kind != ContourRegion::Kind::Outside &&
              h.owner(sampled.region) == path.zone;
          obstacle |= !inside;
          if (inside && sign*(hu - original) > 0 && monotone(field, candidate.cell, p, q, sign)) {
            path.points.push_back({q, patient(q), hu});
            p = q; original = hu; advanced = true; break;
          }
          length *= .5;
        }
        if (advanced) break;
      }
      if (!advanced) {
        path.stop = obstacle ? TrilinearPathStop::Obstacle : TrilinearPathStop::Stationary;
        return;
      }
    }
    path.stop = TrilinearPathStop::Budget;
  };
  trace(result.child);
  if (result.queries < o.maxQueries) trace(result.parent);
  else result.parent.stop = TrilinearPathStop::Budget;
  return result;
}
} // namespace topology
