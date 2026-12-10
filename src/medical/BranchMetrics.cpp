#include "topology/medical/BranchMetrics.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace topology {
namespace {
double diceOf(std::uint64_t t, std::uint64_t n, std::uint64_t r) { return r + n ? 2.0 * double(t) / double(r + n) : 0; }
} // namespace

Blocks displayedBlocks(const BranchSupport &support, const std::vector<unsigned> &representative) {
  const auto count = support.parent.size();
  if (representative.size() != count) throw std::invalid_argument("Representative size differs from the hierarchy");
  Blocks blocks;
  blocks.blockOfBranch.assign(count, 0);
  std::vector<int> block(count, -1);
  for (unsigned b = 0; b < count; ++b)
    if (support.parent[b] < 0) {
      if (!blocks.branch.empty() || representative[b] != b) throw std::invalid_argument("Expected one visible trunk");
      block[b] = 0;
      blocks.branch.push_back(b);
    }
  if (blocks.branch.empty()) throw std::invalid_argument("The hierarchy has no trunk");
  for (unsigned b = 0; b < count; ++b)
    if (representative[b] == b && block[b] < 0) block[b] = int(blocks.branch.size()), blocks.branch.push_back(b);
  for (unsigned b = 0; b < count; ++b) {
    if (representative[b] >= count || block[representative[b]] < 0)
      throw std::invalid_argument("A representative must represent itself");
    blocks.blockOfBranch[b] = unsigned(block[representative[b]]);
  }
  blocks.parent.assign(blocks.branch.size(), -1);
  for (unsigned i = 1; i < blocks.branch.size(); ++i)
    blocks.parent[i] = int(blocks.blockOfBranch[unsigned(support.parent[blocks.branch[i]])]);
  blocks.size.assign(blocks.branch.size(), 0);
  for (auto owner : support.branchOfSample) ++blocks.size[blocks.blockOfBranch[owner]];
  return blocks;
}

std::vector<std::uint64_t> blockOverlap(const BranchSupport &support, const Blocks &blocks,
                                        const std::vector<unsigned> &reference) {
  std::vector<std::uint64_t> overlap(blocks.branch.size(), 0);
  for (auto v : reference) ++overlap[blocks.blockOfBranch[support.branchOfSample.at(v)]];
  return overlap;
}

std::vector<std::uint64_t> subtreeTotals(const Blocks &blocks, const std::vector<std::uint64_t> &perBlock) {
  auto totals = perBlock;
  // Children have lower branch IDs than their parents, so ascending branch order is bottom-up.
  std::vector<unsigned> order(blocks.branch.size());
  std::iota(order.begin(), order.end(), 0u);
  std::sort(order.begin(), order.end(), [&](unsigned x, unsigned y) { return blocks.branch[x] < blocks.branch[y]; });
  for (auto b : order)
    if (blocks.parent[b] >= 0) totals[unsigned(blocks.parent[b])] += totals.at(b);
  return totals;
}

SelectionScore scoreSelection(std::uint64_t overlap, std::uint64_t size, std::uint64_t referenceSize) {
  return {diceOf(overlap, size, referenceSize), referenceSize ? double(overlap) / double(referenceSize) : 0,
          size ? double(overlap) / double(size) : 0};
}

BestSingle bestBlock(const std::vector<std::uint64_t> &overlap, const std::vector<std::uint64_t> &size,
                     std::uint64_t referenceSize) {
  BestSingle best;
  for (unsigned i = 1; i < overlap.size(); ++i) {
    const auto score = scoreSelection(overlap[i], size[i], referenceSize);
    if (best.block < 0 || score.dice > best.score.dice) best = {int(i), score};
  }
  return best;
}

Pick bestUnion(const std::vector<std::uint64_t> &overlap, const std::vector<std::uint64_t> &size,
               const std::vector<std::uint64_t> &leak, std::uint64_t referenceSize, unsigned k,
               std::uint64_t maxLeaked, const std::vector<char> &forbidden) {
  if (overlap.size() != size.size() || leak.size() != size.size())
    throw std::invalid_argument("Block lists differ in size");
  std::vector<unsigned> candidates;
  for (unsigned i = 1; i < size.size(); ++i)
    if (overlap[i] && leak[i] <= maxLeaked && !(i < forbidden.size() && forbidden[i])) candidates.push_back(i);
  std::sort(candidates.begin(), candidates.end(), [&](unsigned x, unsigned y) {
    if (overlap[x] != overlap[y]) return overlap[x] > overlap[y];
    if (size[x] != size[y]) return size[x] < size[y];
    if (leak[x] != leak[y]) return leak[x] < leak[y];
    return x < y;
  });
  // A block dominated by k others (more overlap, no larger, no leakier) can always
  // be exchanged for one of them, so dropping it keeps the optimum.
  std::vector<unsigned> kept;
  for (auto i : candidates) {
    unsigned dominators = 0;
    for (auto j : kept)
      if (size[j] <= size[i] && leak[j] <= leak[i] && ++dominators >= k) break;
    if (dominators < k) kept.push_back(i);
  }
  Pick best;
  Pick current;
  const auto search = [&](const auto &self, std::size_t from) -> void {
    const auto remaining = k - unsigned(current.blocks.size());
    if (!remaining) return;
    for (std::size_t p = from; p < kept.size(); ++p) {
      const auto i = kept[p];
      // Later blocks overlap no more than this one, and every block is at least as large as its overlap.
      const auto gain = std::min<std::uint64_t>(referenceSize - std::min(referenceSize, current.overlap),
                                                remaining * overlap[i]);
      if (diceOf(current.overlap + gain, current.size + gain, referenceSize) <= best.dice) return;
      if (current.leaked + leak[i] > maxLeaked) continue;
      current.blocks.push_back(i);
      current.overlap += overlap[i], current.size += size[i], current.leaked += leak[i];
      const auto value = diceOf(current.overlap, current.size, referenceSize);
      if (value > best.dice) best = current, best.dice = value;
      self(self, p + 1);
      current.blocks.pop_back();
      current.overlap -= overlap[i], current.size -= size[i], current.leaked -= leak[i];
    }
  };
  if (k) search(search, 0);
  return best;
}

PairColoring separatePair(const std::vector<std::uint64_t> &size, const std::vector<std::uint64_t> &overlapA,
                          const std::vector<std::uint64_t> &overlapB, std::uint64_t referenceA,
                          std::uint64_t referenceB, unsigned k, double maxLeak, double minDice) {
  const auto limitA = std::uint64_t(std::floor(maxLeak * double(referenceB) + 1e-9)); // A painting B.
  const auto limitB = std::uint64_t(std::floor(maxLeak * double(referenceA) + 1e-9));
  PairColoring best;
  double bestWorst = -1;
  unsigned budget = 4000;
  std::vector<char> forbidA(size.size(), 0), forbidB(size.size(), 0);
  const auto solve = [&](const auto &self) -> void {
    if (!budget) {
      best.exact = false;
      return;
    }
    --budget;
    const auto a = bestUnion(overlapA, size, overlapB, referenceA, k, limitA, forbidA);
    const auto b = bestUnion(overlapB, size, overlapA, referenceB, k, limitB, forbidB);
    const double worst = std::min(a.dice, b.dice); // Upper bound for this subproblem.
    if (worst <= bestWorst) return;
    unsigned shared = 0;
    for (auto i : a.blocks)
      if (std::find(b.blocks.begin(), b.blocks.end(), i) != b.blocks.end()) shared = i;
    if (!shared) {
      bestWorst = worst;
      best.a = a, best.b = b;
      return;
    }
    forbidA[shared] = 1;
    self(self);
    forbidA[shared] = 0;
    forbidB[shared] = 1;
    self(self);
    forbidB[shared] = 0;
  };
  solve(solve);
  best.leakAB = referenceB ? double(best.a.leaked) / double(referenceB) : 0;
  best.leakBA = referenceA ? double(best.b.leaked) / double(referenceA) : 0;
  best.separated = best.a.dice >= minDice && best.b.dice >= minDice;
  return best;
}

HuInterval bestHuInterval(const std::vector<float> &field, const std::vector<unsigned> &reference) {
  HuInterval best;
  if (field.empty() || reference.empty()) return best;
  const auto range = std::minmax_element(field.begin(), field.end());
  const long low = std::lround(*range.first), high = std::lround(*range.second);
  if (high - low > (1 << 20)) throw std::invalid_argument("Field range too large for 1 HU bins");
  std::vector<std::uint64_t> all(std::size_t(high - low + 1), 0), inside(all.size(), 0);
  for (auto v : field) ++all[std::size_t(std::lround(v) - low)];
  for (auto i : reference) ++inside[std::size_t(std::lround(field.at(i)) - low)];
  std::vector<std::size_t> bins; // An optimal interval starts and ends on bins that hold reference samples.
  for (std::size_t h = 0; h < inside.size(); ++h)
    if (inside[h]) bins.push_back(h);
  const std::uint64_t r = reference.size();
  for (std::size_t i = 0; i < bins.size(); ++i) {
    std::uint64_t t = 0, n = 0;
    std::size_t h = bins[i];
    for (std::size_t j = i; j < bins.size(); ++j) {
      for (; h <= bins[j]; ++h) t += inside[h], n += all[h];
      const double value = diceOf(t, n, r);
      if (value > best.dice) best = {value, float(low + long(bins[i])), float(low + long(bins[j]))};
      if (2.0 * double(r) / double(r + n) <= best.dice) break; // Even full coverage cannot win.
    }
  }
  return best;
}

} // namespace topology
