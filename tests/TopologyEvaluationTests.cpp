// WP3: discrete merge-tree evaluation (docs/plan-implementacion.md, tests 1-7).
#include "topology/medical/TopologyEvaluation.hpp"
#include "topology/medical/VolumeTopology.hpp"
#include <algorithm>
#include <cmath>
#include <deque>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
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
bool near(double a, double b, double eps = 1e-9) { return std::abs(a - b) <= eps; }

struct Field {
  glm::ivec3 dims;
  std::vector<float> f;
  Field(glm::ivec3 d, float value = 0) : dims(d), f(std::size_t(d.x) * d.y * d.z, value) {}
  unsigned id(int x, int y, int z) const { return (z * dims.y + y) * dims.x + x; }
  EvaluationGrid grid() const { return {dims, &f}; }
  void box(glm::ivec3 lo, glm::ivec3 hi, float value) { // hi exclusive
    for (int z = lo.z; z < hi.z; ++z)
      for (int y = lo.y; y < hi.y; ++y)
        for (int x = lo.x; x < hi.x; ++x) f[id(x, y, z)] = value;
  }
  std::vector<unsigned> boxIds(glm::ivec3 lo, glm::ivec3 hi) const {
    std::vector<unsigned> ids;
    for (unsigned i = 0; i < f.size(); ++i) {
      const glm::ivec3 p(i % dims.x, (i / dims.x) % dims.y, i / (dims.x * dims.y));
      if (glm::all(glm::greaterThanEqual(p, lo)) && glm::all(glm::lessThan(p, hi))) ids.push_back(i);
    }
    return ids;
  }
};
Field randomField(glm::ivec3 dims, unsigned seed, int levels) {
  Field field(dims);
  std::mt19937 random(seed);
  for (auto &v : field.f) v = float(random() % unsigned(levels));
  return field;
}
std::vector<unsigned> ball(const Field &field, glm::vec3 centre, float radius) {
  std::vector<unsigned> ids;
  for (unsigned i = 0; i < field.f.size(); ++i) {
    const glm::vec3 p(i % field.dims.x, (i / field.dims.x) % field.dims.y, i / (field.dims.x * field.dims.y));
    if (glm::length(p - centre) <= radius) ids.push_back(i);
  }
  return ids;
}
// Brute force: component of {g >= t} containing seed.
std::vector<unsigned> component(const Field &field, int polarity, unsigned seed, float t) {
  std::vector<char> seen(field.f.size());
  std::vector<unsigned> out;
  if (polarity * field.f[seed] < t) return out;
  std::deque<unsigned> queue{seed};
  seen[seed] = 1;
  while (!queue.empty()) {
    const auto v = queue.front();
    queue.pop_front();
    out.push_back(v);
    const glm::ivec3 p(v % field.dims.x, (v / field.dims.x) % field.dims.y, v / (field.dims.x * field.dims.y));
    for (int a = 0; a < 3; ++a)
      for (int s : {-1, 1}) {
        auto q = p;
        q[a] += s;
        if (q[a] < 0 || q[a] >= field.dims[a]) continue;
        const auto w = field.id(q.x, q.y, q.z);
        if (!seen[w] && polarity * field.f[w] >= t) seen[w] = 1, queue.push_back(w);
      }
  }
  return out;
}
double dice(const std::vector<unsigned> &a, std::vector<unsigned> b) {
  std::sort(b.begin(), b.end());
  std::size_t common = 0;
  for (auto v : a) common += std::binary_search(b.begin(), b.end(), v);
  return a.empty() && b.empty() ? 0 : 2.0 * common / (a.size() + b.size());
}
constexpr BranchCriterion criteria[]{BranchCriterion::Persistence, BranchCriterion::Volume,
                                     BranchCriterion::Hypervolume};

// Test 1 and 2: a barrier gives p = 40, s = 60; touching blocks give s <= 0.
void barrier() {
  Field field({13, 5, 5});
  field.box({1, 1, 1}, {4, 4, 4}, 100);
  field.box({4, 1, 1}, {9, 4, 4}, 40);
  field.box({9, 1, 1}, {12, 4, 4}, 100);
  const auto a = field.boxIds({1, 1, 1}, {4, 4, 4}), b = field.boxIds({9, 1, 1}, {12, 4, 4});
  const auto coreA = erodeCore(field.dims, a), coreB = erodeCore(field.dims, b);
  check(coreA.size() == 1 && coreA[0] == field.id(2, 2, 2), "3x3x3 block erodes to its centre");
  const auto tree = buildMergeTree(field.grid(), 1, {coreA, coreB});
  const auto profileA = profileStructure(field.grid(), a);
  check(profileA.polarity == 1 && profileA.medianCore == 100, "bright block has positive polarity");
  const double level = std::min(orientedQuantile(field.grid(), 1, coreA, .5),
                                orientedQuantile(field.grid(), 1, coreB, .5));
  check(tree.passBetween(0, 1) == 40 && tree.passBetween(1, 0) == 40, "pass across the barrier is 40");
  check(tree.majorityPassBetween(0, 1) == 40 && tree.coherence[0] == 100 && tree.coherence[1] == 100,
        "single-sample cores: bulk pass 40 and coherence 100");
  check(level - tree.passBetween(0, 1) == 60, "separability s = 60");
  check(std::isnan(tree.passBetween(0, 0)), "no self pass");

  for (auto criterion : criteria) {
    const auto h = branchHierarchy(tree, criterion);
    const auto blocks = blocksAtLevel(tree, h, 64);
    const auto eval = evaluateStructure(tree, h, blocks, b);
    check(near(eval.ceiling.dice, 1) && eval.ceiling.k == 1,
          std::string("the dying blob is one exact block: ") + branchCriterionName(criterion));
    check(near(eval.bestSubtree, 1), std::string("best subtree is exact: ") + branchCriterionName(criterion));
  }

  Field touching({10, 5, 5});
  touching.box({1, 1, 1}, {5, 4, 4}, 100);
  touching.box({5, 1, 1}, {9, 4, 4}, 90);
  const auto ta = touching.boxIds({1, 1, 1}, {5, 4, 4}), tb = touching.boxIds({5, 1, 1}, {9, 4, 4});
  const auto ca = erodeCore(touching.dims, ta), cb = erodeCore(touching.dims, tb);
  const auto t2 = buildMergeTree(touching.grid(), 1, {ca, cb});
  const double l2 = std::min(orientedQuantile(touching.grid(), 1, ca, .5), orientedQuantile(touching.grid(), 1, cb, .5));
  check(l2 - t2.passBetween(0, 1) <= 0, "touching blocks without a barrier give s <= 0");

  Field dark({9, 7, 7}, 100);
  dark.box({2, 2, 2}, {7, 5, 5}, -500);
  const auto profile = profileStructure(dark.grid(), dark.boxIds({2, 2, 2}, {7, 5, 5}));
  check(profile.polarity == -1 && profile.coreVoxels == 3 && profile.medianShell == 100,
        "dark block has negative polarity, a 3-sample core and a bright shell");
  check(interiorSeed(field.dims, a) == field.id(2, 2, 2), "interior seed is the deepest sample");
}

// Bulk (majority) pass: vessels inside masks must not decide separability.
struct Pair { float first, majority, coherenceA, coherenceB; };
Pair bulkPass(Field &field, float between, bool vesselThrough, bool checker) {
  field.box({1, 1, 1}, {6, 6, 6}, 60);
  field.box({11, 1, 1}, {16, 6, 6}, 60);
  field.box({6, 1, 1}, {11, 6, 6}, between);
  if (checker)
    for (int z = 1; z < 6; ++z)
      for (int y = 1; y < 6; ++y)
        for (int x = 1; x < 16; ++x)
          if ((x < 6 || x >= 11) && (x + y + z) % 2 == 0) field.f[field.id(x, y, z)] = 100;
  for (int x = 1; x < 16; ++x)
    if (vesselThrough || x < 6 || x >= 11) field.f[field.id(x, 3, 3)] = 150;
  const auto a = erodeCore(field.dims, field.boxIds({1, 1, 1}, {6, 6, 6}));
  const auto b = erodeCore(field.dims, field.boxIds({11, 1, 1}, {16, 6, 6}));
  const auto tree = buildMergeTree(field.grid(), 1, {a, b});
  return {tree.passBetween(0, 1), tree.majorityPassBetween(0, 1), tree.coherence[0], tree.coherence[1]};
}
void majorityPass() {
  Field vessel({17, 7, 7});
  const auto v = bulkPass(vessel, 0, true, false);
  check(v.first == 150 && v.majority == 60 && v.coherenceA == 60 && v.coherenceB == 60,
        "a vessel through both organs: first contact at the vessel, bulk pass at the organs (s = 0)");
  Field barrier({17, 7, 7});
  const auto b = bulkPass(barrier, 40, false, false);
  check(b.first == 40 && b.majority == 40 && std::min(b.coherenceA, b.coherenceB) - b.majority == 20,
        "internal vessels do not hide a real barrier (s = 20)");
  Field fragmented({17, 7, 7});
  const auto f = bulkPass(fragmented, 40, false, true);
  check(f.coherenceA == 60 && f.coherenceB == 60 && f.majority == 40,
        "isolated bright samples do not form the bulk; coherence is where the majority connects");
}

// Tests 3 and 4: partition, nesting, kept counts and monotone death measures.
void hierarchy() {
  const auto field = randomField({11, 10, 9}, 7, 25);
  const auto tree = buildMergeTree(field.grid(), 1);
  check(tree.arcs.back().bottom == noArc, "the last arc is the root");
  std::uint64_t arcSamples = 0;
  for (const auto &arc : tree.arcs) arcSamples += arc.count;
  check(arcSamples == field.f.size(), "arcs partition the grid");
  for (auto criterion : criteria) {
    const auto name = std::string(branchCriterionName(criterion));
    const auto h = branchHierarchy(tree, criterion);
    check(h.branches.size() == tree.maxima, name + ": one branch per maximum");
    bool monotone = true;
    for (const auto &b : h.branches)
      if (b.parent >= 0) {
        const auto &p = h.branches[b.parent];
        monotone = monotone && b.measure <= p.measure && b.deathPosition < p.deathPosition;
      }
    check(monotone, name + ": death measure of a child <= parent, and the parent dies later");
    std::size_t previousKept = 0;
    double previousTau = INFINITY;
    std::vector<unsigned> previousBlock;
    for (unsigned M : {1u, 2u, 4u, 8u, 16u, 32u, 64u, 1024u}) {
      const auto level = blocksAtLevel(tree, h, M);
      std::uint64_t total = 0;
      for (auto n : level.size) total += n;
      std::vector<std::uint64_t> recount(level.size.size());
      std::vector<unsigned> block(field.f.size());
      for (unsigned v = 0; v < field.f.size(); ++v) ++recount[block[v] = level.block(tree, h, v)];
      check(total == field.f.size() && recount == level.size, name + ": blocks partition at M=" + std::to_string(M));
      const auto expected = std::min<std::size_t>(M, h.branches.size() - 1) + 1;
      check(level.keptBranches.size() == expected, name + ": kept branches at M=" + std::to_string(M));
      check(level.keptBranches.size() >= previousKept && level.tau <= previousTau,
            name + ": raising tau never adds branches");
      bool parentsKept = true;
      for (unsigned k = 1; k < level.keptBranches.size(); ++k) {
        const auto parent = h.branches[level.keptBranches[k]].parent;
        parentsKept = parentsKept && parent >= 0 && level.blockOfBranch[parent] == unsigned(level.parentBlock[k]) &&
                      level.keptBranches[level.parentBlock[k]] == unsigned(parent);
      }
      check(parentsKept, name + ": every kept branch has a kept parent");
      const auto sizes = subtreeSizes(level);
      bool sizesOk = sizes.at(0) == field.f.size();
      for (unsigned k = 1; k < level.keptBranches.size(); ++k)
        sizesOk = sizesOk && sizes[k] == h.branches[level.keptBranches[k]].subtreeCount;
      check(sizesOk, name + ": kept subtree sizes equal the subtree region at death");
      if (!previousBlock.empty()) {
        std::map<unsigned, unsigned> coarser; // Fine block -> coarse block must be a function.
        bool nested = true;
        for (unsigned v = 0; v < block.size(); ++v) {
          const auto [it, inserted] = coarser.emplace(block[v], previousBlock[v]);
          nested = nested && (inserted || it->second == previousBlock[v]);
        }
        check(nested, name + ": coarser levels are unions of finer blocks");
      }
      previousKept = level.keptBranches.size();
      previousTau = level.tau;
      previousBlock = block;
    }
  }
}

// Test 5: the prefix ceiling equals brute force over all subsets.
void ceilingBruteForce() {
  std::mt19937 random(99);
  bool ok = true;
  for (int trial = 0; trial < 300; ++trial) {
    const unsigned blocks = 1 + random() % 12;
    std::vector<std::uint64_t> t(blocks), n(blocks);
    std::uint64_t reference = 0;
    for (unsigned i = 0; i < blocks; ++i) {
      n[i] = 1 + random() % 40;
      t[i] = random() % (n[i] + 1);
      reference += t[i];
    }
    reference += random() % 10;
    if (!reference) reference = 1;
    double best = 0;
    for (unsigned mask = 0; mask < (1u << blocks); ++mask) {
      std::uint64_t st = 0, sn = 0;
      for (unsigned i = 0; i < blocks; ++i)
        if (mask >> i & 1) st += t[i], sn += n[i];
      best = std::max(best, 2.0 * st / double(reference + sn));
    }
    const auto prefix = prefixDiceCeiling(t, n, reference);
    std::uint64_t st = 0, sn = 0;
    for (auto b : prefix.chosen) st += t[b], sn += n[b];
    ok = ok && near(prefix.dice, best, 1e-12) && prefix.chosen.size() == prefix.k &&
         near(2.0 * st / double(reference + sn), prefix.dice, 1e-12);
  }
  check(ok, "prefix Dice ceiling equals brute force over subsets");
  const auto empty = prefixDiceCeiling({0, 0}, {3, 4}, 5);
  check(empty.dice == 0 && empty.k == 0, "the empty prefix is allowed");
}

// Test 6: the oracle sweep equals brute force over thresholds, and no kept
// subtree containing the seed beats it.
void oracle() {
  for (unsigned seed : {3u, 4u, 5u}) {
    auto field = randomField({10, 9, 8}, seed, 12);
    const auto reference = ball(field, {4.5f, 4, 3.5f}, 2.6f);
    for (auto v : reference) field.f[v] += 6; // A brighter, noisy object.
    for (int polarity : {1, -1}) {
      const auto order = sweepOrder(field.grid(), polarity);
      const auto result = oracleThreshold(field.grid(), polarity, order, reference);
      check(result.seed == interiorSeed(field.dims, reference), "oracle uses the interior seed");
      std::set<float> values;
      for (auto v : field.f) values.insert(polarity * v);
      double best = 0;
      float bestT = 0;
      for (auto it = values.rbegin(); it != values.rend(); ++it) {
        const auto d = dice(component(field, polarity, result.seed, *it), reference);
        if (d > best) best = d, bestT = *it;
      }
      check(near(result.dice, best, 1e-12) && result.threshold == bestT,
            "oracle sweep equals brute force (seed " + std::to_string(seed) + ", polarity " +
                std::to_string(polarity) + "): " + std::to_string(result.dice) + " vs " + std::to_string(best));
      const auto tree = buildMergeTree(field.grid(), polarity);
      for (auto criterion : criteria) {
        const auto h = branchHierarchy(tree, criterion);
        const auto level = blocksAtLevel(tree, h, 1u << 30);
        const auto eval = evaluateStructure(tree, h, level, reference);
        double chain = 0;
        for (int b = int(level.block(tree, h, result.seed)); b >= 0; b = level.parentBlock[b])
          chain = std::max(chain, eval.subtreeDice[b]);
        check(chain <= result.dice + 1e-12, "no subtree containing the seed beats the oracle threshold");
      }
    }
  }
}

// Test 7: inverting f swaps the join and split trees.
void inversion() {
  const auto field = randomField({9, 8, 7}, 11, 30);
  Field negated = field;
  for (auto &v : negated.f) v = -v;
  const auto cores = std::vector<std::vector<unsigned>>{{field.id(1, 1, 1), field.id(2, 2, 2)}, {field.id(6, 5, 4)}};
  const auto join = buildMergeTree(field.grid(), -1, cores), split = buildMergeTree(negated.grid(), 1, cores);
  bool same = join.order == split.order && join.arcOf == split.arcOf && join.maxima == split.maxima &&
              join.saddles == split.saddles && join.children == split.children;
  for (std::size_t i = 0; i < 4; ++i)
    same = same && ((std::isnan(join.pass[i]) && std::isnan(split.pass[i])) || join.pass[i] == split.pass[i]);
  for (std::size_t i = 0; i < 4; ++i)
    same = same && ((std::isnan(join.majorityPass[i]) && std::isnan(split.majorityPass[i])) ||
                    join.majorityPass[i] == split.majorityPass[i]);
  same = same && join.coherence == split.coherence;
  check(same, "join tree of f equals split tree of -f");
}

// Masks for qualitative figures: ceiling blocks, best subtree and oracle component.
void exportedMasks() {
  auto field = randomField({10, 9, 8}, 21, 12);
  const auto reference = ball(field, {4.5f, 4, 3.5f}, 2.6f);
  for (auto v : reference) field.f[v] += 8;
  const auto tree = buildMergeTree(field.grid(), 1);
  const auto h = branchHierarchy(tree, BranchCriterion::Volume);
  const auto level = blocksAtLevel(tree, h, 16);
  const auto eval = evaluateStructure(tree, h, level, reference);
  const auto ceilingMask = samplesInBlocks(tree, h, level, eval.ceiling.chosen);
  check(near(dice(ceilingMask, reference), eval.ceiling.dice), "ceiling mask reproduces the ceiling Dice");
  const auto subtreeMask = samplesInSubtree(tree, h, level, eval.bestSubtreeBlock);
  check(near(dice(subtreeMask, reference), eval.bestSubtree), "subtree mask reproduces the best subtree Dice");
  const auto oracle = oracleThreshold(field.grid(), 1, sweepOrder(field.grid(), 1), reference);
  const auto component = thresholdComponent(field.grid(), 1, oracle.seed, oracle.threshold);
  check(component.size() == oracle.componentSize && near(dice(component, reference), oracle.dice),
        "oracle component reproduces the oracle Dice");
  check(std::is_sorted(ceilingMask.begin(), ceilingMask.end()) && std::is_sorted(component.begin(), component.end()),
        "exported masks are sorted sample IDs");
}

void projections() {
  Field field({8, 10, 6});
  const auto front = field.boxIds({2, 1, 1}, {5, 3, 4}), back = field.boxIds({2, 6, 1}, {5, 8, 4});
  check(near(projectionOverlap(field.dims, 1, front, back), 1), "stacked along y: full overlap in the y projection");
  check(near(projectionOverlap(field.dims, 0, front, back), 0), "stacked along y: disjoint in the x projection");
  glm::mat4 permuted(0);
  permuted[0] = {0, 0, 2, 0}; // voxel x -> patient z
  permuted[1] = {1.5f, 0, 0, 0}; // voxel y -> patient x
  permuted[2] = {0, -1.5f, 0, 0}; // voxel z -> patient y
  permuted[3] = {0, 0, 0, 1};
  check(alignedVoxelAxis(permuted, 0) == 1 && alignedVoxelAxis(permuted, 1) == 2, "voxel axis aligned with patient axes");
}

void discovery() {
  // Three structures; blocks 0 (root) .. 4.
  const std::vector<std::vector<double>> subtree{{0, .9, .1, 0, 0}, {0, 0, .2, .6, 0}, {.1, 0, 0, 0, .4}};
  const auto r1 = discoveryRecall(subtree, {1, 2, 3, 4}, 5, 1);
  const auto r3 = discoveryRecall(subtree, {1, 2, 3, 4}, 5, 3);
  check(near(r1.recall, 1.0 / 3) && near(r3.recall, 2.0 / 3), "recall@k counts Dice >= 0.5 in the first k suggestions");
  const auto again = discoveryRecall(subtree, {1, 2, 3, 4}, 5, 3);
  check(again.randomMean == r3.randomMean && again.randomStd == r3.randomStd, "random baseline is deterministic");
  check(near(discoveryRecall(subtree, {1, 2, 3, 4}, 5, 4).randomMean, 2.0 / 3), "k = all blocks: random equals full recall");
}
} // namespace

// The barrier index must use the connectivity of the tree it explains: the leaves of
// TTK's merge trees are the extrema of a 14-neighbour sweep, not of the 6-neighbour one.
void ttkConnectivity() {
  bool extrema = true, differs = false;
  for (unsigned seed = 1; seed <= 12; ++seed) {
    MedicalVolume volume;
    volume.dimensions = {6, 5, 4};
    volume.density.resize(120);
    std::iota(volume.density.begin(), volume.density.end(), 0.f);
    std::shuffle(volume.density.begin(), volume.density.end(), std::mt19937(seed));
    const auto box = cropRectangularVolume(volume, VolumeBox{glm::ivec3(0), volume.dimensions}, ScalarField::Hounsfield);
    const EvaluationGrid grid{volume.dimensions, &volume.density};
    for (const bool split : {true, false}) {
      const auto ttk = volumeMergeTree(box, split);
      std::vector<unsigned> degree(ttk.nodes.size(), 0);
      for (const auto &e : ttk.edges) ++degree[e.from], ++degree[e.to];
      std::set<unsigned> leaves;
      const unsigned rootSample = unsigned(
          (split ? std::min_element(volume.density.begin(), volume.density.end())
                 : std::max_element(volume.density.begin(), volume.density.end())) - volume.density.begin());
      for (unsigned n = 0; n < ttk.nodes.size(); ++n)
        if (ttk.nodes[n].interval != GraphNode::superarcRegionInterval && degree[n] == 1 &&
            ttk.nodes[n].members.at(0) != rootSample)
          leaves.insert(ttk.nodes[n].members.at(0));
      const auto extremaOf = [&](int connectivity) {
        const auto tree = buildMergeTree(grid, split ? 1 : -1, {}, connectivity);
        std::set<unsigned> found;
        for (const auto &arc : tree.arcs)
          if (!arc.childCount) found.insert(arc.top);
        return found;
      };
      extrema = extrema && extremaOf(14) == leaves;
      differs = differs || extremaOf(6) != leaves;
    }
  }
  check(extrema, "14-neighbour extrema are exactly the leaves of the TTK merge trees");
  check(differs, "the fixtures distinguish 14 from 6 neighbours");
  bool rejected = false;
  Field flat({2, 2, 2});
  try { buildMergeTree(flat.grid(), 1, {}, 26); } catch (const std::invalid_argument &) { rejected = true; }
  check(rejected, "an unsupported connectivity is rejected");
}
int main() {
  barrier();
  majorityPass();
  hierarchy();
  ceilingBruteForce();
  oracle();
  inversion();
  exportedMasks();
  projections();
  discovery();
  ttkConnectivity();
  if (failures) {
    std::cerr << failures << " failure(s)\n";
    return 1;
  }
  std::cout << "PASS topology evaluation: barrier, hierarchy, ceiling, oracle, inversion, projection, discovery\n";
  return 0;
}
