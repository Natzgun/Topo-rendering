#include "topology/medical/TrilinearCancellation.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace topology {
namespace {
void require(bool condition, const char *message) {
  if (!condition) throw std::invalid_argument(message);
}
bool finite(glm::dvec3 p) {
  return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z);
}
void validate(TrilinearScaleBias t) {
  require(std::isfinite(t.scale) && t.scale >= 0 && std::isfinite(t.bias),
          "Cancellation scale/bias must be finite and scale nonnegative");
}
void validate(const TrilinearCancellationTube &tube) {
  require(std::isfinite(tube.sigma) && tube.sigma > 1 && tube.points.size() >= 2,
          "Cancellation tube requires sigma > 1 and at least two points");
  double previous = -std::numeric_limits<double>::infinity();
  for (const auto &p : tube.points) {
    require(std::isfinite(p.value) && p.value > previous && finite(p.positionMm) &&
                std::isfinite(p.radiusMm) && p.radiusMm >= 0 && std::isfinite(p.replacement),
            "Invalid cancellation tube point or non-increasing scalar keys");
    if (std::isfinite(previous))
      require(std::isfinite(p.value - previous), "Cancellation scalar interval overflows");
    previous = p.value;
  }
}
TrilinearTubePoint lookup(const TrilinearCancellationTube &tube, double value) {
  // Endpoint clamping is explicit, as with clamp-to-edge GPU lookup tables.
  // A geometric constructor must provide tails compatible with zone boundaries.
  if (value <= tube.points.front().value) return tube.points.front();
  if (value >= tube.points.back().value) return tube.points.back();
  const auto hi = std::upper_bound(tube.points.begin(), tube.points.end(), value,
      [](double v, const auto &p) { return v < p.value; });
  const auto &b = *hi, &a = *std::prev(hi);
  const double t = (value - a.value)/(b.value - a.value);
  return {value, glm::mix(a.positionMm, b.positionMm, t),
      (1 - t)*a.radiusMm + t*b.radiusMm, (1 - t)*a.replacement + t*b.replacement};
}
} // namespace

double TrilinearScaleBias::apply(double v) const {
  // Keep the identity bitwise unchanged, including signed zero.
  if (scale == 1 && bias == 0) return v;
  return scale*v + bias;
}
TrilinearScaleBias TrilinearScaleBias::then(TrilinearScaleBias next) const {
  validate(*this); validate(next);
  TrilinearScaleBias result{next.scale*scale, next.scale*bias + next.bias};
  validate(result);
  return result;
}
TrilinearCancellation::TrilinearCancellation(const ContourBranches &hierarchy)
    : hierarchy_(&hierarchy) {
  require(hierarchy.branches.size() <= std::size_t(std::numeric_limits<int>::max()),
          "Cancellation branch IDs exceed signed index capacity");
  std::vector<uint8_t> seen(hierarchy.branches.size());
  std::vector<unsigned> path;
  for (unsigned i = 0; i < hierarchy.branches.size(); ++i) {
    path.clear();
    int p = int(i);
    while (p >= 0) {
      require(std::size_t(p) < hierarchy.branches.size() && seen[p] != 1,
              "Cancellation requires an acyclic branch hierarchy");
      if (seen[p] == 2) break;
      seen[p] = 1;
      path.push_back(unsigned(p));
      p = hierarchy.branches[p].parent;
    }
    while (!path.empty()) {
      seen[path.back()] = 2;
      parentFirst_.push_back(path.back());
      path.pop_back();
    }
  }
  rebuild({});
}
void TrilinearCancellation::rebuild(
    const std::vector<TrilinearCancellationOperation> &operations) {
  const auto &branches = hierarchy_->branches;
  std::vector<TrilinearScaleBias> transforms(branches.size());
  std::vector<TrilinearCancellationTube> tubes;
  std::vector<bool> cancelled(branches.size());
  for (const auto &op : operations) {
    require(op.branch < branches.size() && branches[op.branch].parent >= 0,
            "Cannot cancel a missing or root branch");
    require(!cancelled[op.branch], "Branch is already cancelled");
    // Child-first operations are reversible and avoid applying a new child
    // cancellation to an ancestor that has already disappeared.
    for (int p = branches[op.branch].parent; p >= 0; p = branches[p].parent)
      require(!cancelled[p], "Cancel descendants before their ancestors");
    validate(op.transform);
    std::vector<bool> affected(branches.size());
    for (unsigned i : parentFirst_) {
      affected[i] = i == op.branch || (branches[i].parent >= 0 && affected[branches[i].parent]);
      if (affected[i]) transforms[i] = transforms[i].then(op.transform);
    }
    // Later ancestor scalings affect both the keys and replacement values of
    // older descendant tubes. Positions/radii remain in patient millimeters.
    tubes.erase(std::remove_if(tubes.begin(), tubes.end(), [&](auto &tube) {
      if (!affected[tube.zone]) return false;
      if (op.transform.scale == 0) return true;
      for (auto &p : tube.points) {
        p.value = op.transform.apply(p.value);
        p.replacement = op.transform.apply(p.replacement);
      }
      validate(tube); // Refuse overflow or lost distinguishability of keys.
      return false;
    }), tubes.end());
    require(op.tubes.size() <= 2, "A cancellation has at most child and parent tubes");
    std::vector<unsigned> zones;
    for (const auto &tube : op.tubes) {
      require(tube.zone == op.branch || tube.zone == unsigned(branches[op.branch].parent),
              "Tube must belong to the cancelled branch or its direct parent");
      require(std::find(zones.begin(), zones.end(), tube.zone) == zones.end(),
              "Duplicate tube zone in cancellation");
      require(transforms[tube.zone].scale > 0, "Flattened zone cannot have a smooth tube");
      validate(tube);
      zones.push_back(tube.zone);
      tubes.push_back(tube);
    }
    cancelled[op.branch] = true;
  }
  std::vector<std::vector<unsigned>> zoneTubes(branches.size());
  for (unsigned i = 0; i < tubes.size(); ++i) zoneTubes[tubes[i].zone].push_back(i);
  // Commit only after validation: append/undo cannot leave a partial state.
  transforms_.swap(transforms);
  tubes_.swap(tubes);
  zoneTubes_.swap(zoneTubes);
}
void TrilinearCancellation::append(TrilinearCancellationOperation operation) {
  auto next = operations_;
  next.push_back(std::move(operation));
  rebuild(next);
  operations_.swap(next);
}
bool TrilinearCancellation::undo() {
  if (operations_.empty()) return false;
  auto next = operations_;
  next.pop_back();
  rebuild(next);
  operations_.swap(next);
  return true;
}
TrilinearCancellationSample TrilinearCancellation::sample(
    unsigned zone, glm::dvec3 position, double hu) const {
  require(std::isfinite(hu) && finite(position), "Nonfinite cancellation sample");
  const double vin = transforms_.at(zone).apply(hu);
  require(std::isfinite(vin), "Cancellation scalar overflow");
  TrilinearCancellationSample result{vin, 0, -1};
  for (unsigned id : zoneTubes_.at(zone)) {
    const auto &tube = tubes_[id];
    const auto p = lookup(tube, vin);
    if (p.radiusMm == 0) continue;
    const double distance = glm::length(position - p.positionMm);
    const double b = std::clamp(tube.sigma*(1 - distance/p.radiusMm), 0., 1.);
    // VII.B: one most-influential tube, not a sequential sum of modifications.
    // Equal saturated influences retain canonical operation/table order.
    if (b > result.blend) {
      result = {(1 - b)*vin + b*p.replacement, b, int(id)};
      require(std::isfinite(result.value), "Cancellation blend overflow");
    }
  }
  return result;
}
} // namespace topology
