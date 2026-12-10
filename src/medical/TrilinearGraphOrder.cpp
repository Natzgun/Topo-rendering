#include "TrilinearGraphOrder.hpp"
#include "TrilinearExact.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace topology::detail {
namespace {
using Id = TrilinearImplicitGraph::Id;
// Binary64 enclosure [center - radius, center + radius] of an exact height.
// Conversions and one square root err by a few units in the last place; the
// relative slack 2^-38 and an absolute 2^-1000 leave a wide margin, including
// the rounding of the bound sums themselves. Nonfinite values never decide.
struct Enclosure { double center = 0, radius = 0; };
constexpr double slack = 0x1p-38, minimumRadius = 0x1p-1000;
Enclosure enclose(const TrilinearCriticalValue &value) {
  const double a = value.a.convert_to<double>();
  double center = a, magnitude = std::abs(a);
  if (value.b != 0 && value.d != 0) {
    const double r = value.b.convert_to<double>()*std::sqrt(value.d.convert_to<double>());
    center += r;
    magnitude += std::abs(r);
  }
  const double radius = magnitude*slack + minimumRadius;
  if (!std::isfinite(center) || !std::isfinite(radius))
    return {0, std::numeric_limits<double>::infinity()};
  return {center, radius};
}
std::vector<Id> nativeOrder(const std::vector<float> &density, const TrilinearBuildOptions &options,
                            std::size_t total) {
  const auto n = density.size();
  std::vector<Id> result(n);
  if (!n) return result;
  const auto range = std::minmax_element(density.begin(), density.end());
  const double lo = *range.first, hi = *range.second;
  const bool integral = hi - lo <= 1048576 &&
      std::all_of(density.begin(), density.end(), [](float v) { return std::trunc(v) == v; });
  if (integral) {
    // Counting order is stable, so equal HU keep increasing graph IDs.
    std::vector<std::size_t> offsets(std::size_t(hi - lo) + 2);
    for (std::size_t id = 0; id < n; ++id) ++offsets[std::size_t(double(density[id]) - lo) + 1];
    std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
    for (std::size_t id = 0; id < n; ++id) {
      if (!(id % 65536)) options.checkpoint(TrilinearBuildStage::Order, 0, total);
      result[offsets[std::size_t(double(density[id]) - lo)]++] = Id(id);
    }
    return result;
  }
  // Contiguous keys avoid a random CT access per comparison.
  std::vector<std::pair<float, Id>> keyed(n);
  for (std::size_t id = 0; id < n; ++id) keyed[id] = {density[id], Id(id)};
  std::size_t comparisons = 0;
  std::sort(keyed.begin(), keyed.end(), [&](const auto &a, const auto &b) {
    if (!(++comparisons % 65536)) options.checkpoint(TrilinearBuildStage::Order, 0, total);
    return a.first < b.first || (!(b.first < a.first) && a.second < b.second);
  });
  for (std::size_t i = 0; i < n; ++i) result[i] = keyed[i].second;
  return result;
}
} // namespace
TrilinearGraphOrder trilinearGraphOrder(const TrilinearImplicitGraph &graph,
                                        const TrilinearBuildOptions &options) {
  const std::size_t n = graph.size(), natives = graph.nativeCount();
  const auto &density = graph.source->density;
  options.checkpoint(TrilinearBuildStage::Order, 0, n);
  std::vector<Enclosure> boxes(n - natives);
  for (std::size_t e = 0; e < boxes.size(); ++e) {
    if (!(e % 65536)) options.checkpoint(TrilinearBuildStage::Order, 0, n);
    boxes[e] = enclose(graph.value(Id(natives + e)));
  }
  const auto enclosure = [&](Id id) {
    return id < natives ? Enclosure{double(density[id]), 0} : boxes[id - natives];
  };
  // Same sign as graph.compare, deciding by enclosures whenever they separate.
  const auto compare = [&](Id a, Id b) {
    if (a < natives && b < natives) {
      const float x = density[a], y = density[b];
      return x < y ? -1 : x > y ? 1 : 0;
    }
    const auto x = enclosure(a), y = enclosure(b);
    if (x.center + x.radius < y.center - y.radius) return -1;
    if (y.center + y.radius < x.center - x.radius) return 1;
    return graph.compare(a, b);
  };
  const auto natural = nativeOrder(density, options, n);
  std::vector<Id> events(n - natives);
  std::iota(events.begin(), events.end(), Id(natives));
  std::size_t comparisons = 0;
  std::sort(events.begin(), events.end(), [&](Id a, Id b) {
    if (!(++comparisons % 65536)) options.checkpoint(TrilinearBuildStage::Order, 0, n);
    const int sign = compare(a, b);
    return sign ? sign < 0 : a < b;
  });
  TrilinearGraphOrder result;
  result.order.reserve(n);
  result.rank.resize(n);
  std::size_t i = 0, j = 0;
  Id rank = 0;
  while (i < natural.size() || j < events.size()) {
    if (!(result.order.size() % 65536)) options.checkpoint(TrilinearBuildStage::Order, result.order.size(), n);
    // Native IDs precede event IDs, so equal heights take the native first.
    const bool native = j == events.size() ||
        (i < natural.size() && compare(natural[i], events[j]) <= 0);
    const Id id = native ? natural[i++] : events[j++];
    if (!result.order.empty() && compare(result.order.back(), id) != 0) ++rank;
    result.rank[id] = rank;
    result.order.push_back(id);
  }
  options.checkpoint(TrilinearBuildStage::Order, n, n);
  return result;
}
} // namespace topology::detail
