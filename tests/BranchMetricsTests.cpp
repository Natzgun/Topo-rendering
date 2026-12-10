// Metrics of the viewer-tree evaluation (docs/plan-pruebas.md): blocks, best
// selections, simultaneous colouring of two structures and the HU interval
// comparator. Each optimiser is checked against exhaustive search.
#include "topology/medical/BranchMetrics.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <string>

using namespace topology;
namespace {
int failures = 0;
void check(bool condition, const std::string &message) {
  if (!condition) {
    ++failures;
    std::cerr << "FAIL: " << message << '\n';
  }
}
using Counts = std::vector<std::uint64_t>;
double dice(std::uint64_t t, std::uint64_t n, std::uint64_t r) { return r + n ? 2.0 * double(t) / double(r + n) : 0; }

void blockTables() {
  // Branches 0 and 1 are children of 2; 2 is a child of the trunk 3.
  BranchSupport support;
  support.parent = {2, 2, 3, -1};
  support.branchOfSample = {0, 0, 1, 2, 2, 2, 3, 3};
  const std::vector<unsigned> shown{0, 2, 2, 3}; // Branch 1 is grouped into 2.
  const auto blocks = displayedBlocks(support, shown);
  check(blocks.branch.size() == 3 && blocks.branch[0] == 3, "block 0 is the trunk");
  const auto of = [&](unsigned b) { return blocks.blockOfBranch.at(b); };
  check(of(1) == of(2) && of(0) != of(2) && of(3) == 0, "a grouped branch belongs to its representative");
  check(blocks.size[of(2)] == 4 && blocks.size[of(0)] == 2 && blocks.size[0] == 2, "block sizes");
  check(blocks.parent[0] == -1 && blocks.parent[of(0)] == int(of(2)) && blocks.parent[of(2)] == 0, "block parents");
  const auto t = blockOverlap(support, blocks, {1, 2, 7});
  check(t[of(0)] == 1 && t[of(2)] == 1 && t[0] == 1, "reference samples per block");
  const auto subtree = subtreeTotals(blocks, blocks.size);
  check(subtree[of(2)] == 6 && subtree[of(0)] == 2 && subtree[0] == 8, "subtree totals include descendants");
  const auto score = scoreSelection(3, 4, 6);
  check(score.dice == 0.6 && score.coverage == 0.5 && score.purity == 0.75, "Dice, coverage and purity");
  check(scoreSelection(0, 0, 6).dice == 0 && scoreSelection(0, 0, 6).purity == 0, "an empty selection scores zero");
  const auto single = bestBlock({100, 3, 1}, {100, 4, 1}, 6);
  check(single.block == 1 && single.score.dice == 0.6, "the trunk is never the best block");
  check(bestBlock({6}, {8}, 6).block == -1, "without non-trunk blocks there is no best block");
}

// Exhaustive optimum over subsets of non-trunk blocks.
double bruteUnion(const Counts &t, const Counts &n, const Counts &leak, std::uint64_t r, unsigned k,
                  std::uint64_t limit) {
  double best = 0;
  for (unsigned mask = 0; mask < (1u << t.size()); mask += 2) {
    if (unsigned(__builtin_popcount(mask)) > k) continue;
    std::uint64_t a = 0, b = 0, c = 0;
    for (unsigned i = 0; i < t.size(); ++i)
      if (mask >> i & 1) a += t[i], b += n[i], c += leak[i];
    if (c <= limit) best = std::max(best, dice(a, b, r));
  }
  return best;
}
double brutePair(const Counts &n, const Counts &ta, const Counts &tb, std::uint64_t ra, std::uint64_t rb, unsigned k,
                 double maxLeak) {
  double best = 0;
  std::size_t combinations = 1;
  for (std::size_t i = 1; i < n.size(); ++i) combinations *= 3;
  for (std::size_t code = 0; code < combinations; ++code) {
    std::uint64_t at = 0, an = 0, al = 0, bt = 0, bn = 0, bl = 0;
    unsigned ak = 0, bk = 0;
    std::size_t rest = code;
    for (std::size_t i = 1; i < n.size(); ++i, rest /= 3) {
      if (rest % 3 == 1) ++ak, at += ta[i], an += n[i], al += tb[i];
      if (rest % 3 == 2) ++bk, bt += tb[i], bn += n[i], bl += ta[i];
    }
    if (ak > k || bk > k || double(al) > maxLeak * double(rb) || double(bl) > maxLeak * double(ra)) continue;
    best = std::max(best, std::min(dice(at, an, ra), dice(bt, bn, rb)));
  }
  return best;
}

void optimisers() {
  std::mt19937 random(7);
  bool unions = true, leaks = true, pairs = true, consistent = true;
  for (int trial = 0; trial < 400; ++trial) {
    const unsigned m = 2 + random() % 8, k = 1 + random() % 3;
    Counts n(m), ta(m), tb(m);
    std::uint64_t ra = 0, rb = 0;
    for (unsigned i = 0; i < m; ++i) {
      n[i] = 1 + random() % 40;
      ta[i] = random() % 3 ? random() % (n[i] + 1) : 0;
      tb[i] = random() % 3 ? random() % (n[i] - ta[i] + 1) : 0;
      ra += ta[i], rb += tb[i];
    }
    ra += random() % 5 + 1, rb += random() % 5 + 1;
    const Counts none(m, 0);
    const auto free = bestUnion(ta, n, none, ra, k, 0);
    unions = unions && std::abs(free.dice - bruteUnion(ta, n, none, ra, k, 0)) < 1e-12 && free.blocks.size() <= k;
    const std::uint64_t limit = rb / 5;
    const auto bounded = bestUnion(ta, n, tb, ra, k, limit);
    leaks = leaks && std::abs(bounded.dice - bruteUnion(ta, n, tb, ra, k, limit)) < 1e-12 && bounded.leaked <= limit;
    const auto both = separatePair(n, ta, tb, ra, rb, k, .2, .5);
    pairs = pairs && both.exact &&
            std::abs(std::min(both.a.dice, both.b.dice) - brutePair(n, ta, tb, ra, rb, k, .2)) < 1e-12;
    for (auto block : both.a.blocks)
      consistent = consistent && block != 0 &&
                   std::find(both.b.blocks.begin(), both.b.blocks.end(), block) == both.b.blocks.end();
    consistent = consistent && both.leakAB <= .2 + 1e-12 && both.leakBA <= .2 + 1e-12 &&
                 both.separated == (both.a.dice >= .5 && both.b.dice >= .5);
  }
  check(unions, "best union of at most k blocks equals exhaustive search");
  check(leaks, "best union under a leak limit equals exhaustive search");
  check(pairs, "simultaneous colouring maximises the worse Dice (exhaustive search)");
  check(consistent, "colours never share a block, never use the trunk and respect the leak limit");
  // One block claimed by both structures can only get one colour.
  const auto shared = separatePair({100, 20}, {0, 10}, {0, 10}, 10, 10, 1, 1.0, .5);
  check(std::min(shared.a.dice, shared.b.dice) == 0 && !shared.separated, "a shared block cannot separate a pair");
}

void interval() {
  std::mt19937 random(11);
  bool exact = true;
  for (int trial = 0; trial < 200; ++trial) {
    std::vector<float> field(60);
    for (auto &v : field) v = float(int(random() % 12) - 6);
    std::vector<unsigned> reference;
    for (unsigned i = 0; i < field.size(); ++i)
      if (random() % 4 == 0 || (field[i] > 1 && random() % 2)) reference.push_back(i);
    if (reference.empty()) continue;
    double best = 0;
    for (int low = -6; low <= 5; ++low)
      for (int high = low; high <= 5; ++high) {
        std::uint64_t t = 0, n = 0;
        for (auto v : field) n += v >= low && v <= high;
        for (auto i : reference) t += field[i] >= low && field[i] <= high;
        best = std::max(best, dice(t, n, reference.size()));
      }
    const auto found = bestHuInterval(field, reference);
    exact = exact && std::abs(found.dice - best) < 1e-12;
  }
  check(exact, "best HU interval equals exhaustive search");
}
} // namespace

int main() {
  blockTables();
  optimisers();
  interval();
  if (failures) return 1;
  std::cout << "PASS branch metrics: blocks, best selections, pair colouring, HU interval\n";
  return 0;
}
