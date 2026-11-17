#include "topology/medical/TrilinearCancellationConstruction.hpp"
#include <algorithm>
#include <cmath>

namespace topology {
TrilinearCancellationConstruction trilinearConstructCancellation(
    const TrilinearContourTree &tree, const ContourBranches &h, unsigned branch,
    const TrilinearPathOptions &pathOptions, const TrilinearRadiusOptions &radiusOptions) {
  TrilinearCancellationConstruction result;
  result.paths = trilinearCancellationPaths(tree, h, branch, pathOptions);
  const auto &paths = result.paths;
  if (paths.saddle.kind == TrilinearLocationKind::Unresolved) {
    result.reason = paths.saddle.reason; return result;
  }
  if (paths.child.stop == TrilinearPathStop::Budget || paths.parent.stop == TrilinearPathStop::Budget) {
    result.reason = "Path construction exhausted its explicit work budget"; return result;
  }
  if (paths.child.points.empty() || paths.parent.points.empty()) {
    result.reason = "Both paths require a physical saddle seed"; return result;
  }
  const double saddle = paths.child.points.front().originalHu;
  const auto flatten = [&](const char *reason) {
    result.operation = TrilinearCancellationOperation{branch, {0, saddle}, {}};
    result.flattening = true; result.reason = reason;
  };
  if (paths.child.points.size() < 2 || paths.parent.points.size() < 2) {
    flatten("No significant child/parent path; explicit saddle flattening");
    return result;
  }
  // No tolerance-based comparison may claim that an obstructed tip is the
  // actual extremum. IV requires truncating the remaining child zone there.
  const auto childSample = trilinearProductionSample(tree, paths.child.points.back().indexPosition);
  if (compareTrilinearCriticalValues({childSample.value, 0, 0}, tree.nodes.at(h.branches[branch].extremum).value)) {
    result.reason = "Child path stops before its extremum; scalar truncation is required";
    return result;
  }
  const double childTip = paths.child.points.back().originalHu;
  const double parentTip = paths.parent.points.back().originalHu;
  const double sign = childTip > saddle ? 1 : -1;
  const double dc = sign*(childTip - saddle), dp = sign*(parentTip - saddle);
  if (!(dc > 0 && dp > 0)) {
    flatten("No monotone scalar room in the parent path; explicit saddle flattening");
    return result;
  }
  result.radii = trilinearTubeRadii(tree, h, paths, radiusOptions);
  if (result.radii.budgetExceeded) {
    result.reason = "Obstacle-radius construction exhausted its explicit work budget";
    return result;
  }
  if (result.radii.baseMm <= radiusOptions.toleranceMm) {
    flatten("No significant obstacle-free saddle ball; explicit saddle flattening");
    return result;
  }
  if (!result.radii.interpolatedIntervalsSafe ||
      (!result.radii.childMm.empty() && result.radii.childMm.front() <= radiusOptions.toleranceMm)) {
    // Clearance of separate balls does not certify the interpolated interval.
    // Refine actual geometry, retaining a SINGLE total query budget, rather
    // than accepting an unverified capsule or silently switching to flattening.
    const double finer = pathOptions.stepMm*.5;
    if (finer > std::max(pathOptions.minimumStepMm, radiusOptions.toleranceMm*.25) &&
        result.paths.queries < pathOptions.maxQueries && result.radii.queries < radiusOptions.maxQueries) {
      auto po = pathOptions; auto ro = radiusOptions;
      po.stepMm = finer;
      po.maxQueries -= result.paths.queries; ro.maxQueries -= result.radii.queries;
      auto refined = trilinearConstructCancellation(tree, h, branch, po, ro);
      refined.paths.queries += result.paths.queries; refined.radii.queries += result.radii.queries;
      return refined;
    }
    result.reason = "Interpolated tube intervals require finer geometric subdivision";
    return result;
  }
  if (result.radii.childMm.front() <= radiusOptions.toleranceMm) {
    result.reason = "Certified intervals leave no significant shared saddle cross-section";
    return result;
  }
  // A strict margin leaves scalar room for reversal even when a parent path is
  // blocked below the child extremum. Scaling is uniform ABOUT THE SADDLE.
  const double scale = dp > dc ? 1 : .75*dp/dc;
  TrilinearCancellationOperation operation{branch, {scale, (1 - scale)*saddle}, {}};
  const double scaledTip = operation.transform.apply(childTip);
  const double liftedSaddle = saddle + sign*(scale*dc + dp)*.5;
  const auto table = [&](const TrilinearCancellationPath &path, const auto &radii, bool child) {
    TrilinearCancellationTube tube; tube.zone = path.zone;
    const double extent = path.points.back().originalHu - saddle;
    for (std::size_t i = 0; i < path.points.size(); ++i) {
      const auto &p = path.points[i];
      const double t = (p.originalHu - saddle)/extent;
      tube.points.push_back({child ? operation.transform.apply(p.originalHu) : p.originalHu,
          p.positionMm, radii[i], (1 - t)*liftedSaddle + t*(child ? scaledTip : parentTip)});
    }
    if (sign < 0) std::reverse(tube.points.begin(), tube.points.end());
    return tube;
  };
  operation.tubes = {table(paths.child, result.radii.childMm, true),
                     table(paths.parent, result.radii.parentMm, false)};
  // Reuse canonical numerical validation; this is not connectivity validation.
  TrilinearCancellation validation(h);
  validation.append(operation);
  result.operation = std::move(operation);
  result.reason = scale < 1 ? "Generated tubes with saddle-centered child scaling" : "Generated child/parent tubes";
  return result;
}
} // namespace topology
