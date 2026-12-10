#pragma once
// Reference-based measures of viewer-tree selections (docs/plan-pruebas.md).
// Reference masks only score selections; they never build a tree or rank branches.
#include "topology/medical/BranchNavigation.hpp"
#include <cstdint>
#include <vector>

namespace topology {

// Displayed blocks of one detail level. Block 0 is the trunk (context).
struct Blocks {
  std::vector<unsigned> branch;        // Block -> representative branch.
  std::vector<unsigned> blockOfBranch; // Every branch -> block of its representative.
  std::vector<int> parent;             // Parent block, -1 for the trunk.
  std::vector<std::uint64_t> size;     // Samples per block.
};
Blocks displayedBlocks(const BranchSupport &support, const std::vector<unsigned> &representative);
// |block ∩ reference| per block.
std::vector<std::uint64_t> blockOverlap(const BranchSupport &support, const Blocks &blocks,
                                        const std::vector<unsigned> &reference);
// Per-block value accumulated with all descendant blocks.
std::vector<std::uint64_t> subtreeTotals(const Blocks &blocks, const std::vector<std::uint64_t> &perBlock);

struct SelectionScore {
  double dice = 0, coverage = 0, purity = 0;
};
SelectionScore scoreSelection(std::uint64_t overlap, std::uint64_t size, std::uint64_t referenceSize);

struct BestSingle {
  int block = -1; // -1 when only the trunk exists.
  SelectionScore score;
};
// Highest Dice over non-trunk blocks, from per-block (or per-subtree) totals.
BestSingle bestBlock(const std::vector<std::uint64_t> &overlap, const std::vector<std::uint64_t> &size,
                     std::uint64_t referenceSize);

struct Pick {
  std::vector<unsigned> blocks;
  double dice = 0;
  std::uint64_t overlap = 0, size = 0, leaked = 0;
};
// Exact best union of at most k non-trunk blocks with sum(leak) <= maxLeaked.
Pick bestUnion(const std::vector<std::uint64_t> &overlap, const std::vector<std::uint64_t> &size,
               const std::vector<std::uint64_t> &leak, std::uint64_t referenceSize, unsigned k,
               std::uint64_t maxLeaked, const std::vector<char> &forbidden = {});

struct PairColoring {
  Pick a, b;
  double leakAB = 0, leakBA = 0; // Fraction of the other structure painted by each colour.
  bool separated = false;
  bool exact = true;             // False when the search budget was exhausted.
};
// Two colours at once: at most k blocks each, no block in both, each painting at
// most maxLeak of the other structure. Maximises the worse of the two Dice.
PairColoring separatePair(const std::vector<std::uint64_t> &size, const std::vector<std::uint64_t> &overlapA,
                          const std::vector<std::uint64_t> &overlapB, std::uint64_t referenceA,
                          std::uint64_t referenceB, unsigned k, double maxLeak = .1, double minDice = .7);

struct HuInterval {
  double dice = 0;
  float low = 0, high = 0;
};
// Oracle global comparator: best Dice of {low <= f <= high} over 1 HU bins.
HuInterval bestHuInterval(const std::vector<float> &field, const std::vector<unsigned> &reference);

} // namespace topology
