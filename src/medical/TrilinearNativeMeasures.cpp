#include "TrilinearNativeMeasures.hpp"
#include "TrilinearExact.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>

namespace topology::detail {
namespace {
struct Sum { long double volume = 0, hu = 0; };
struct Fenwick {
  std::vector<Sum> sums;
  explicit Fenwick(std::size_t n) : sums(n + 1) {}
  void add(std::size_t i, Sum value) {
    for (++i; i < sums.size(); i += i & -i) {
      sums[i].volume += value.volume; sums[i].hu += value.hu;
    }
  }
  Sum prefix(std::size_t i) const {
    Sum result;
    for (; i; i -= i & -i) { result.volume += sums[i].volume; result.hu += sums[i].hu; }
    return result;
  }
  Sum interval(std::size_t begin, std::size_t end) const {
    const auto a = prefix(begin), b = prefix(end);
    return {b.volume - a.volume, b.hu - a.hu};
  }
};
} // namespace
void trilinearNativeMeasures(const TrilinearContourTree &tree, const MedicalVolume &source,
    const ContourBranches &hierarchy, std::vector<TrilinearBranchMeasures> &measures,
    std::vector<unsigned> &owners, const std::vector<long double> &attachments,
    long double voxelVolume, std::size_t maxSamples, const TrilinearBuildOptions &options) {
  const auto n = source.density.size(), branches = hierarchy.branches.size();
  if (n > maxSamples) throw std::length_error("Native branch measures exceed sample budget");
  constexpr unsigned absent = std::numeric_limits<unsigned>::max();
  std::vector<unsigned> first(branches, absent), next(branches, absent), begin(branches), end(branches);
  for (unsigned b = 0; b < branches; ++b) if (const int p = hierarchy.branches[b].parent; p >= 0) {
    if (unsigned(p) <= b) throw std::logic_error("Branch parents must follow children");
    next[b] = first[p]; first[p] = b;
  }
  std::vector<std::pair<unsigned, bool>> pending;
  for (unsigned b = 0; b < branches; ++b) if (hierarchy.branches[b].parent < 0) pending.emplace_back(b, false);
  unsigned clock = 0;
  while (!pending.empty()) {
    const auto [b, closing] = pending.back(); pending.pop_back();
    if (closing) { end[b] = clock; continue; }
    begin[b] = clock++;
    pending.emplace_back(b, true);
    for (unsigned child = first[b]; child != absent; child = next[child]) pending.emplace_back(child, false);
  }
  const auto d = source.dimensions;
  const auto weight = [&](std::size_t id) {
    long double w = voxelVolume;
    const int p[3]{int(id % d.x), int((id / d.x) % d.y), int(id / (std::size_t(d.x)*d.y))};
    for (int axis = 0; axis < 3; ++axis) if (!p[axis] || p[axis] == d[axis] - 1) w /= 2;
    return w;
  };
  std::vector<Sum> totals(branches);
  for (unsigned id = 0; id < n; ++id) {
    if (!(id % 4096)) options.checkpoint(TrilinearBuildStage::Measures, id, 2*n);
    const auto b = owners[id] = hierarchy.owner(tree.vertexRegions[id]);
    const auto w = weight(id);
    const long double hu = source.density[id];
    measures[b].ownVolumeMm3 += w;
    measures[b].ownHypervolumeHuMm3 += w*std::abs(hu - attachments[b]);
    totals[b].volume += w; totals[b].hu += w*hu;
  }
  for (unsigned b = 0; b < branches; ++b)
    if (const int p = hierarchy.branches[b].parent; p >= 0) {
      totals[p].volume += totals[b].volume; totals[p].hu += totals[b].hu;
    }
  std::vector<unsigned> samples(n);
  const auto range = std::minmax_element(source.density.begin(), source.density.end());
  const double lo = *range.first, hi = *range.second;
  const bool integral = hi - lo <= 1048576 && std::trunc(lo) == lo && std::trunc(hi) == hi &&
      std::all_of(source.density.begin(), source.density.end(), [](float value) { return std::trunc(value) == value; });
  if (integral) {
    // Exact counting order of already integral HU, never quantization.
    std::vector<std::size_t> counts(std::size_t(hi - lo) + 1);
    for (unsigned id = 0; id < n; ++id) {
      if (!(id % 65536)) options.checkpoint(TrilinearBuildStage::Measures, n, 2*n);
      ++counts[std::size_t(double(source.density[id]) - lo)];
    }
    std::size_t offset = 0;
    for (auto &count : counts) { const auto size = count; count = offset; offset += size; }
    for (unsigned id = 0; id < n; ++id) {
      if (!(id % 65536)) options.checkpoint(TrilinearBuildStage::Measures, n, 2*n);
      samples[counts[std::size_t(double(source.density[id]) - lo)]++] = id;
    }
  } else {
    std::iota(samples.begin(), samples.end(), 0);
    std::size_t comparisons = 0;
    std::sort(samples.begin(), samples.end(), [&](unsigned a, unsigned b) {
      if (!(++comparisons % 65536)) options.checkpoint(TrilinearBuildStage::Measures, n, 2*n);
      return source.density[a] < source.density[b];
    });
  }
  std::vector<unsigned> order(branches);
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](unsigned a, unsigned b) {
    return hierarchy.branches[a].saddle < hierarchy.branches[b].saddle;
  });
  Fenwick below(branches);
  std::size_t position = 0;
  for (unsigned b : order) {
    const auto &attachment = tree.nodes[hierarchy.branches[b].saddle].value;
    while (position < n) {
      const float hu = source.density[samples[position]];
      if (compare({binary(hu), 0, 0}, attachment) > 0) break;
      // One exact comparison per HU group, not per sample or ancestor.
      do {
        const unsigned id = samples[position++];
        const auto w = weight(id);
        below.add(begin[owners[id]], {w, w*hu});
        if (!(position % 4096)) options.checkpoint(TrilinearBuildStage::Measures, n + position, 2*n);
      } while (position < n && source.density[samples[position]] == hu);
    }
    const auto lower = below.interval(begin[b], end[b]);
    measures[b].subtreeVolumeMm3 = totals[b].volume;
    const long double hyper = totals[b].hu - 2*lower.hu +
        attachments[b]*(2*lower.volume - totals[b].volume);
    measures[b].subtreeHypervolumeHuMm3 = std::max(0.L, hyper);
  }
  options.checkpoint(TrilinearBuildStage::Measures, 2*n, 2*n);
}
} // namespace topology::detail
