#include "topology/medical/TopologyEvaluation.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <deque>
#include <numeric>
#include <random>
#include <stdexcept>

namespace topology {
namespace {
constexpr unsigned unvisited = std::numeric_limits<unsigned>::max();
__extension__ typedef unsigned __int128 Wide; // Exact products of sample counts.

void requireGrid(const EvaluationGrid &grid) {
  if (!grid.field || grid.field->size() != grid.size() || grid.size() == 0 ||
      grid.size() >= std::size_t(unvisited))
    throw std::invalid_argument("Evaluation grid and field sizes differ, or the grid is empty or too large");
}
std::uint32_t ascendingBits(float value) {
  value += 0.0f; // -0 -> +0, so equal values share one key.
  std::uint32_t u;
  std::memcpy(&u, &value, sizeof u);
  return (u & 0x80000000u) ? ~u : (u | 0x80000000u);
}
glm::ivec3 coordinates(glm::ivec3 d, unsigned v) {
  return {int(v % unsigned(d.x)), int((v / unsigned(d.x)) % unsigned(d.y)), int(v / (unsigned(d.x) * unsigned(d.y)))};
}
template <class F> void forNeighbors(glm::ivec3 d, unsigned v, F visit) {
  const auto p = coordinates(d, v);
  const unsigned sx = 1, sy = unsigned(d.x), sz = unsigned(d.x) * unsigned(d.y);
  if (p.x > 0) visit(v - sx);
  if (p.x + 1 < d.x) visit(v + sx);
  if (p.y > 0) visit(v - sy);
  if (p.y + 1 < d.y) visit(v + sy);
  if (p.z > 0) visit(v - sz);
  if (p.z + 1 < d.z) visit(v + sz);
}

// Dense membership of a sorted sample list inside its bounding box (+margin).
struct LocalMask {
  glm::ivec3 grid{}, low{}, high{}, extent{};
  std::vector<std::uint8_t> bits;
  LocalMask(glm::ivec3 dimensions, const std::vector<unsigned> &samples, int margin) : grid(dimensions) {
    low = dimensions, high = glm::ivec3(-1);
    for (auto v : samples) {
      const auto p = coordinates(dimensions, v);
      low = glm::min(low, p), high = glm::max(high, p);
    }
    if (samples.empty()) low = high = glm::ivec3(0);
    low = glm::max(low - margin, glm::ivec3(0));
    high = glm::min(high + margin + 1, dimensions);
    extent = glm::max(high - low, glm::ivec3(0));
    bits.assign(std::size_t(extent.x) * extent.y * extent.z, 0);
    for (auto v : samples) bits[local(coordinates(dimensions, v))] = 1;
  }
  std::size_t local(glm::ivec3 p) const {
    const auto q = p - low;
    return (std::size_t(q.z) * extent.y + q.y) * extent.x + q.x;
  }
  bool inside(glm::ivec3 p) const { return glm::all(glm::greaterThanEqual(p, low)) && glm::all(glm::lessThan(p, high)); }
  bool contains(unsigned v) const {
    const auto p = coordinates(grid, v);
    return inside(p) && bits[local(p)];
  }
};

struct UnionFind {
  std::vector<unsigned> parent;
  std::vector<std::uint8_t> rank;
  explicit UnionFind(std::size_t n) : parent(n, unvisited), rank(n, 0) {}
  bool visited(unsigned v) const { return parent[v] != unvisited; }
  unsigned find(unsigned x) {
    while (parent[x] != x) x = parent[x] = parent[parent[x]];
    return x;
  }
  unsigned unite(unsigned a, unsigned b) {
    if (a == b) return a;
    if (rank[a] < rank[b]) std::swap(a, b);
    parent[b] = a;
    if (rank[a] == rank[b]) ++rank[a];
    return a;
  }
};
// Edges of TTK's Freudenthal triangulation of an image: offsets in {0,1}^3 mirrored
// in x (main diagonal (-1,1,1)) and their negatives. Verified against TTK in the tests.
template <class F> void forTriangulationNeighbors(glm::ivec3 d, unsigned v, F visit) {
  const auto p = coordinates(d, v);
  for (int corner = 1; corner < 8; ++corner)
    for (int sign : {-1, 1}) {
      const auto q = p + sign * glm::ivec3(-(corner & 1), (corner >> 1) & 1, corner >> 2);
      if (glm::all(glm::greaterThanEqual(q, glm::ivec3(0))) && glm::all(glm::lessThan(q, d)))
        visit((unsigned(q.z) * unsigned(d.y) + unsigned(q.y)) * unsigned(d.x) + unsigned(q.x));
    }
}
// Distinct component roots among the already inserted neighbours of v.
unsigned neighborRoots(glm::ivec3 d, unsigned v, UnionFind &uf, std::array<unsigned, 14> &roots, int connectivity) {
  unsigned n = 0;
  const auto add = [&](unsigned w) {
    if (!uf.visited(w)) return;
    const auto r = uf.find(w);
    if (std::find(roots.begin(), roots.begin() + n, r) == roots.begin() + n) roots[n++] = r;
  };
  if (connectivity == 14) forTriangulationNeighbors(d, v, add);
  else forNeighbors(d, v, add);
  return n;
}
bool lessRatio(std::uint64_t ta, std::uint64_t na, std::uint64_t tb, std::uint64_t nb) { // ta/na < tb/nb
  return (Wide)ta * nb < (Wide)tb * na;
}
} // namespace

const char *branchCriterionName(BranchCriterion criterion) {
  switch (criterion) {
  case BranchCriterion::Persistence: return "persistence";
  case BranchCriterion::Volume: return "volume";
  case BranchCriterion::Hypervolume: return "hypervolume";
  }
  return "unknown";
}

std::vector<unsigned> sweepOrder(const EvaluationGrid &grid, int polarity) {
  requireGrid(grid);
  if (polarity != 1 && polarity != -1) throw std::invalid_argument("Polarity must be +1 or -1");
  const auto &f = *grid.field;
  std::vector<std::uint64_t> keys(f.size());
  for (std::size_t i = 0; i < f.size(); ++i) {
    const float g = float(polarity) * f[i];
    if (!std::isfinite(g)) throw std::invalid_argument("Evaluation field must be finite");
    keys[i] = (std::uint64_t(~ascendingBits(g)) << 32) | i; // g descending, index ascending.
  }
  std::sort(keys.begin(), keys.end());
  std::vector<unsigned> order(f.size());
  for (std::size_t i = 0; i < keys.size(); ++i) order[i] = unsigned(keys[i] & 0xffffffffu);
  return order;
}

MergeTree buildMergeTree(const EvaluationGrid &grid, int polarity, const std::vector<std::vector<unsigned>> &cores,
                         int connectivity) {
  if (cores.size() > maxPassStructures) throw std::invalid_argument("Too many structures for pass values");
  if (connectivity != 6 && connectivity != 14) throw std::invalid_argument("Connectivity must be 6 or 14");
  MergeTree tree;
  tree.polarity = polarity;
  tree.grid = grid;
  tree.order = sweepOrder(grid, polarity);
  const auto n = grid.size();
  const auto d = grid.dimensions;
  const std::size_t K = cores.size();
  // Core labels: dense first label plus a sorted list for samples in several cores.
  std::vector<std::uint8_t> coreLabel(K ? n : 0, 0);
  std::vector<std::pair<unsigned, unsigned>> extraLabels;
  for (std::size_t k = 0; k < K; ++k)
    for (auto v : cores[k]) {
      if (v >= n) throw std::invalid_argument("Core sample outside the grid");
      if (!coreLabel[v]) coreLabel[v] = std::uint8_t(k + 1);
      else extraLabels.emplace_back(v, unsigned(k));
    }
  std::sort(extraLabels.begin(), extraLabels.end());
  tree.passStructures = K;
  tree.pass.assign(K * K, std::numeric_limits<float>::quiet_NaN());
  using Set = std::bitset<maxPassStructures>;
  std::vector<Set> arcSets;
  // Bulk pass: per-component tallies of core samples (sparse; only components
  // that contain core samples own one).
  std::vector<std::uint64_t> coreSize(K);
  for (std::size_t k = 0; k < K; ++k) coreSize[k] = cores[k].size();
  tree.majorityPass.assign(K * K, std::numeric_limits<float>::quiet_NaN());
  tree.coherence.assign(K, std::numeric_limits<float>::quiet_NaN());
  struct Tally {
    std::vector<std::pair<unsigned, std::uint64_t>> counts;
    Set majority;
  };
  std::vector<Tally> tallies;
  std::vector<unsigned> freeTallies, tallyOfArc;
  constexpr unsigned noTally = std::numeric_limits<unsigned>::max();
  const auto pairMajorities = [&](const Set &majority, float value) {
    for (auto x = majority._Find_first(); x < K; x = majority._Find_next(x))
      for (auto y = majority._Find_next(x); y < K; y = majority._Find_next(y))
        if (std::isnan(tree.majorityPass[x * K + y]))
          tree.majorityPass[x * K + y] = tree.majorityPass[y * K + x] = value;
  };
  const auto promote = [&](Tally &tally, unsigned label, std::uint64_t count, float value) {
    if (tally.majority[label] || 2 * count < coreSize[label]) return false;
    tally.majority.set(label);
    if (std::isnan(tree.coherence[label])) tree.coherence[label] = value;
    return true;
  };
  const auto connect = [&](const Set &a, const Set &b, float value) {
    if (a == b) return;
    for (auto x = a._Find_first(); x < K; x = a._Find_next(x))
      for (auto y = b._Find_first(); y < K; y = b._Find_next(y))
        if (x != y && std::isnan(tree.pass[x * K + y])) tree.pass[x * K + y] = tree.pass[y * K + x] = value;
  };

  UnionFind uf(n);
  std::vector<unsigned> componentArc(n, noArc);
  tree.arcOf.assign(n, noArc);
  std::array<unsigned, 14> roots{};
  std::vector<unsigned> childArcs;
  const auto newArc = [&](unsigned v, float g, unsigned position) {
    MergeArc arc;
    arc.top = v, arc.topValue = g, arc.topPosition = position;
    arc.firstChild = unsigned(tree.children.size());
    tree.arcs.push_back(arc);
    if (K) arcSets.emplace_back(), tallyOfArc.push_back(noTally);
    return unsigned(tree.arcs.size() - 1);
  };
  for (unsigned position = 0; position < n; ++position) {
    const auto v = tree.order[position];
    const float g = tree.g(v);
    const auto count = neighborRoots(d, v, uf, roots, connectivity);
    unsigned arc;
    if (count == 0) {
      arc = newArc(v, g, position);
      uf.parent[v] = v;
      ++tree.maxima;
    } else if (count == 1) {
      arc = componentArc[roots[0]];
      uf.parent[v] = roots[0];
    } else {
      childArcs.clear();
      for (unsigned i = 0; i < count; ++i) childArcs.push_back(componentArc[roots[i]]);
      std::sort(childArcs.begin(), childArcs.end());
      arc = newArc(v, g, position);
      ++tree.saddles;
      Set merged;
      for (auto child : childArcs) {
        auto &c = tree.arcs[child];
        c.bottom = v, c.bottomValue = g, c.bottomPosition = position;
        tree.children.push_back(child);
        if (K) {
          connect(merged, arcSets[child], g);
          merged |= arcSets[child];
        }
      }
      tree.arcs[arc].childCount = count;
      if (K) {
        arcSets[arc] = merged;
        // Merge the children's tallies into the largest one.
        unsigned base = noTally;
        for (auto child : childArcs) {
          const auto t = tallyOfArc[child];
          if (t != noTally && (base == noTally || tallies[t].counts.size() > tallies[base].counts.size())) base = t;
        }
        if (base != noTally) {
          const Set before = tallies[base].majority;
          for (auto child : childArcs) {
            const auto t = tallyOfArc[child];
            if (t == noTally || t == base) continue;
            auto &into = tallies[base];
            into.majority |= tallies[t].majority;
            for (const auto &[label, n] : tallies[t].counts) {
              auto it = std::find_if(into.counts.begin(), into.counts.end(), [&](auto &c) { return c.first == label; });
              if (it == into.counts.end()) into.counts.emplace_back(label, n), it = into.counts.end() - 1;
              else it->second += n;
              promote(into, label, it->second, g);
            }
            tallies[t] = {};
            freeTallies.push_back(t);
          }
          if (tallies[base].majority != before) pairMajorities(tallies[base].majority, g);
          tallyOfArc[arc] = base;
        }
      }
      unsigned root = roots[0];
      for (unsigned i = 1; i < count; ++i) root = uf.unite(root, roots[i]);
      uf.parent[v] = root;
    }
    componentArc[uf.find(v)] = arc;
    tree.arcOf[v] = arc;
    tree.arcs[arc].count += 1;
    tree.arcs[arc].sum += g;
    if (K && coreLabel[v]) {
      const auto tally = [&](unsigned label) {
        auto &index = tallyOfArc[arc];
        if (index == noTally) {
          if (freeTallies.empty()) index = unsigned(tallies.size()), tallies.emplace_back();
          else index = freeTallies.back(), freeTallies.pop_back();
        }
        auto &t = tallies[index];
        auto it = std::find_if(t.counts.begin(), t.counts.end(), [&](auto &c) { return c.first == label; });
        if (it == t.counts.end()) t.counts.emplace_back(label, 0), it = t.counts.end() - 1;
        if (promote(t, label, ++it->second, g)) pairMajorities(t.majority, g);
      };
      tally(coreLabel[v] - 1u);
      for (auto it = std::lower_bound(extraLabels.begin(), extraLabels.end(), std::make_pair(v, 0u));
           it != extraLabels.end() && it->first == v; ++it)
        tally(it->second);
      const auto add = [&](unsigned label) {
        if (arcSets[arc][label]) return;
        Set single;
        single.set(label);
        connect(arcSets[arc], single, g);
        arcSets[arc].set(label);
      };
      add(coreLabel[v] - 1u);
      for (auto it = std::lower_bound(extraLabels.begin(), extraLabels.end(), std::make_pair(v, 0u));
           it != extraLabels.end() && it->first == v; ++it)
        add(it->second);
    }
  }
  return tree;
}

BranchHierarchy branchHierarchy(const MergeTree &tree, BranchCriterion criterion) {
  BranchHierarchy h;
  h.criterion = criterion;
  const auto arcs = tree.arcs.size();
  h.branchOfArc.assign(arcs, 0);
  std::vector<std::uint64_t> subCount(arcs);
  std::vector<double> subSum(arcs);
  for (unsigned a = 0; a < arcs; ++a) {
    const auto &arc = tree.arcs[a];
    subCount[a] = arc.count, subSum[a] = arc.sum;
    if (!arc.childCount) {
      EvaluationBranch branch;
      branch.extremum = arc.top;
      branch.birth = arc.topValue;
      h.branches.push_back(branch);
      h.branchOfArc[a] = unsigned(h.branches.size() - 1);
      continue;
    }
    const double s = arc.topValue;
    const auto first = tree.children.begin() + arc.firstChild;
    const auto last = first + arc.childCount;
    const auto measure = [&](unsigned child) -> double {
      const auto &b = h.branches[h.branchOfArc[child]];
      switch (criterion) {
      case BranchCriterion::Persistence: return double(b.birth) - s;
      case BranchCriterion::Volume: return double(subCount[child]);
      case BranchCriterion::Hypervolume: return subSum[child] - double(subCount[child]) * s;
      }
      return 0;
    };
    const auto better = [&](unsigned x, unsigned y) { // Does child x survive over child y?
      const auto mx = measure(x), my = measure(y);
      if (mx != my) return mx > my;
      return h.branches[h.branchOfArc[x]].extremum < h.branches[h.branchOfArc[y]].extremum;
    };
    auto survivor = *first;
    for (auto it = first + 1; it != last; ++it)
      if (better(*it, survivor)) survivor = *it;
    const auto kept = h.branchOfArc[survivor];
    for (auto it = first; it != last; ++it) {
      subCount[a] += subCount[*it], subSum[a] += subSum[*it];
      if (*it == survivor) continue;
      auto &dying = h.branches[h.branchOfArc[*it]];
      dying.death = arc.topValue;
      dying.parent = int(kept);
      dying.measure = measure(*it);
      dying.deathPosition = arc.topPosition;
      dying.subtreeCount = subCount[*it];
    }
    h.branchOfArc[a] = kept;
  }
  h.root = h.branchOfArc[arcs - 1];
  auto &root = h.branches[h.root];
  root.measure = std::numeric_limits<double>::infinity();
  root.death = tree.g(tree.order.back());
  root.subtreeCount = tree.order.size();
  for (unsigned b = 0; b < h.branches.size(); ++b)
    if (b != h.root) h.ranking.push_back(b);
  std::sort(h.ranking.begin(), h.ranking.end(), [&](unsigned x, unsigned y) {
    const auto &a = h.branches[x], &b = h.branches[y];
    if (a.measure != b.measure) return a.measure > b.measure;
    if (a.deathPosition != b.deathPosition) return a.deathPosition > b.deathPosition;
    return x < y;
  });
  h.byDeath.resize(h.branches.size());
  std::iota(h.byDeath.begin(), h.byDeath.end(), 0u);
  std::sort(h.byDeath.begin(), h.byDeath.end(), [&](unsigned x, unsigned y) {
    const auto px = h.branches[x].deathPosition, py = h.branches[y].deathPosition;
    return px != py ? px > py : x < y;
  });
  return h;
}

BlockLevel blocksAtLevel(const MergeTree &tree, const BranchHierarchy &h, unsigned M) {
  BlockLevel level;
  level.requested = M;
  const auto kept = std::min<std::size_t>(M, h.ranking.size());
  level.keptBranches.push_back(h.root);
  level.keptBranches.insert(level.keptBranches.end(), h.ranking.begin(), h.ranking.begin() + kept);
  level.tau = kept ? h.branches[h.ranking[kept - 1]].measure : std::numeric_limits<double>::infinity();
  level.blockOfBranch.assign(h.branches.size(), unvisited);
  for (unsigned i = 0; i < level.keptBranches.size(); ++i) level.blockOfBranch[level.keptBranches[i]] = i;
  for (auto b : h.byDeath)
    if (level.blockOfBranch[b] == unvisited) level.blockOfBranch[b] = level.blockOfBranch[h.branches[b].parent];
  level.parentBlock.assign(level.keptBranches.size(), -1);
  for (unsigned i = 1; i < level.keptBranches.size(); ++i)
    level.parentBlock[i] = int(level.blockOfBranch[h.branches[level.keptBranches[i]].parent]);
  level.size.assign(level.keptBranches.size(), 0);
  for (unsigned a = 0; a < tree.arcs.size(); ++a) level.size[level.blockOfBranch[h.branchOfArc[a]]] += tree.arcs[a].count;
  level.postorder.resize(level.keptBranches.size());
  std::iota(level.postorder.begin(), level.postorder.end(), 0u);
  std::sort(level.postorder.begin(), level.postorder.end(), [&](unsigned x, unsigned y) {
    return h.branches[level.keptBranches[x]].deathPosition < h.branches[level.keptBranches[y]].deathPosition;
  });
  return level;
}

std::vector<std::uint64_t> subtreeSizes(const BlockLevel &level) {
  auto sizes = level.size;
  for (auto b : level.postorder)
    if (level.parentBlock[b] >= 0) sizes[level.parentBlock[b]] += sizes[b];
  return sizes;
}

std::vector<unsigned> samplesInBlocks(const MergeTree &tree, const BranchHierarchy &h, const BlockLevel &level,
                                      const std::vector<unsigned> &blocks) {
  std::vector<char> chosen(level.keptBranches.size(), 0);
  for (auto b : blocks) chosen.at(b) = 1;
  std::vector<unsigned> samples;
  for (unsigned v = 0; v < tree.arcOf.size(); ++v)
    if (chosen[level.block(tree, h, v)]) samples.push_back(v);
  return samples;
}

std::vector<unsigned> samplesInSubtree(const MergeTree &tree, const BranchHierarchy &h, const BlockLevel &level,
                                       unsigned block) {
  std::vector<char> inside(level.keptBranches.size(), 0);
  inside.at(block) = 1;
  // Reverse postorder visits parents before children.
  for (auto it = level.postorder.rbegin(); it != level.postorder.rend(); ++it)
    if (level.parentBlock[*it] >= 0 && inside[level.parentBlock[*it]]) inside[*it] = 1;
  std::vector<unsigned> blocks;
  for (unsigned b = 0; b < inside.size(); ++b)
    if (inside[b]) blocks.push_back(b);
  return samplesInBlocks(tree, h, level, blocks);
}

PrefixCeiling prefixDiceCeiling(const std::vector<std::uint64_t> &t, const std::vector<std::uint64_t> &n,
                                std::uint64_t referenceSize) {
  if (t.size() != n.size()) throw std::invalid_argument("Block overlap and size lists differ");
  std::vector<unsigned> candidates;
  for (unsigned i = 0; i < t.size(); ++i)
    if (t[i]) candidates.push_back(i); // Blocks without overlap only enlarge the denominator.
  std::sort(candidates.begin(), candidates.end(), [&](unsigned a, unsigned b) {
    if (lessRatio(t[b], n[b], t[a], n[a])) return true;
    if (lessRatio(t[a], n[a], t[b], n[b])) return false;
    return a < b;
  });
  PrefixCeiling result;
  std::uint64_t bestT = 0, bestDen = referenceSize ? referenceSize : 1, sumT = 0, sumN = 0;
  for (unsigned i = 0; i < candidates.size(); ++i) {
    sumT += t[candidates[i]], sumN += n[candidates[i]];
    const auto den = referenceSize + sumN;
    if ((Wide)sumT * bestDen > (Wide)bestT * den) bestT = sumT, bestDen = den, result.k = i + 1;
  }
  result.dice = 2.0 * double(bestT) / double(bestDen);
  result.chosen.assign(candidates.begin(), candidates.begin() + result.k);
  return result;
}

StructureAtLevel evaluateStructure(const MergeTree &tree, const BranchHierarchy &h, const BlockLevel &level,
                                   const std::vector<unsigned> &reference) {
  StructureAtLevel result;
  const auto blocks = level.keptBranches.size();
  result.t.assign(blocks, 0);
  for (auto v : reference) ++result.t[level.block(tree, h, v)];
  const std::uint64_t R = reference.size();
  result.ceiling = prefixDiceCeiling(result.t, level.size, R);
  auto subT = result.t;
  auto subN = level.size;
  for (auto b : level.postorder)
    if (level.parentBlock[b] >= 0) subT[level.parentBlock[b]] += subT[b], subN[level.parentBlock[b]] += subN[b];
  result.subtreeDice.resize(blocks);
  for (unsigned b = 0; b < blocks; ++b) {
    result.subtreeDice[b] = 2.0 * double(subT[b]) / double(R + subN[b]);
    if (result.subtreeDice[b] > result.bestSubtree) result.bestSubtree = result.subtreeDice[b], result.bestSubtreeBlock = b;
  }
  return result;
}

double ceilingLeak(const MergeTree &tree, const BranchHierarchy &h, const BlockLevel &level,
                   const std::vector<unsigned> &chosenBlocks, const std::vector<unsigned> &other) {
  if (other.empty()) return std::numeric_limits<double>::quiet_NaN();
  std::vector<char> chosen(level.keptBranches.size(), 0);
  for (auto b : chosenBlocks) chosen.at(b) = 1;
  std::uint64_t inside = 0;
  for (auto v : other) inside += chosen[level.block(tree, h, v)];
  return double(inside) / double(other.size());
}

std::vector<unsigned> erodeCore(glm::ivec3 d, const std::vector<unsigned> &reference) {
  const LocalMask mask(d, reference, 1);
  std::vector<unsigned> core;
  for (auto v : reference) {
    const auto p = coordinates(d, v);
    bool interior = true;
    for (int a = 0; a < 3 && interior; ++a)
      for (int s : {-1, 1}) {
        auto q = p;
        q[a] += s;
        if (q[a] < 0 || q[a] >= d[a] || !mask.bits[mask.local(q)]) { interior = false; break; }
      }
    if (interior) core.push_back(v);
  }
  return core;
}

std::vector<unsigned> outerShell(glm::ivec3 d, const std::vector<unsigned> &reference, unsigned width) {
  LocalMask mask(d, reference, int(width));
  std::vector<std::uint8_t> distance(mask.bits.size(), 0);
  std::deque<unsigned> queue;
  for (auto v : reference) queue.push_back(v);
  std::vector<unsigned> shell;
  while (!queue.empty()) {
    const auto v = queue.front();
    queue.pop_front();
    const auto p = coordinates(d, v);
    const auto dv = mask.bits[mask.local(p)] ? 0u : unsigned(distance[mask.local(p)]);
    if (dv == width) continue;
    forNeighbors(d, v, [&](unsigned w) {
      const auto q = coordinates(d, w);
      const auto i = mask.local(q);
      if (mask.bits[i] || distance[i]) return;
      distance[i] = std::uint8_t(dv + 1);
      shell.push_back(w);
      queue.push_back(w);
    });
  }
  std::sort(shell.begin(), shell.end());
  return shell;
}

double orientedQuantile(const EvaluationGrid &grid, int polarity, const std::vector<unsigned> &samples, double q) {
  if (samples.empty()) return std::numeric_limits<double>::quiet_NaN();
  std::vector<float> values;
  values.reserve(samples.size());
  for (auto v : samples) values.push_back(float(polarity) * (*grid.field)[v]);
  const auto k = std::size_t(q * double(values.size() - 1));
  std::nth_element(values.begin(), values.begin() + k, values.end());
  return values[k];
}

StructureProfile profileStructure(const EvaluationGrid &grid, const std::vector<unsigned> &reference) {
  requireGrid(grid);
  StructureProfile profile;
  profile.voxels = reference.size();
  if (reference.empty()) {
    profile.status = "not evaluable: empty mask";
    return profile;
  }
  const auto core = erodeCore(grid.dimensions, reference);
  const auto shell = outerShell(grid.dimensions, reference, 3);
  profile.coreVoxels = core.size();
  profile.shellVoxels = shell.size();
  profile.medianShell = orientedQuantile(grid, 1, shell, .5);
  if (core.empty()) {
    profile.status = "not evaluable: empty core";
    return profile;
  }
  profile.medianCore = orientedQuantile(grid, 1, core, .5);
  profile.q25Core = orientedQuantile(grid, 1, core, .25);
  profile.polarity = shell.empty() || profile.medianCore >= profile.medianShell ? 1 : -1;
  return profile;
}

unsigned interiorSeed(glm::ivec3 d, const std::vector<unsigned> &reference) {
  if (reference.empty()) throw std::invalid_argument("Interior seed of an empty mask");
  const LocalMask mask(d, reference, 1);
  std::vector<unsigned> distance(mask.bits.size(), 0);
  std::deque<unsigned> queue;
  for (auto v : reference) {
    const auto p = coordinates(d, v);
    bool boundary = false;
    for (int a = 0; a < 3; ++a)
      for (int s : {-1, 1}) {
        auto q = p;
        q[a] += s;
        boundary = boundary || q[a] < 0 || q[a] >= d[a] || !mask.bits[mask.local(q)];
      }
    if (boundary) distance[mask.local(p)] = 1, queue.push_back(v);
  }
  while (!queue.empty()) {
    const auto v = queue.front();
    queue.pop_front();
    const auto dv = distance[mask.local(coordinates(d, v))];
    forNeighbors(d, v, [&](unsigned w) {
      const auto i = mask.local(coordinates(d, w));
      if (!mask.bits[i] || distance[i]) return;
      distance[i] = dv + 1;
      queue.push_back(w);
    });
  }
  unsigned best = reference.front(), bestDistance = 0;
  for (auto v : reference) // Sorted IDs: the first maximum has the smallest ID.
    if (const auto dv = distance[mask.local(coordinates(d, v))]; dv > bestDistance) best = v, bestDistance = dv;
  return best;
}

OracleThreshold oracleThreshold(const EvaluationGrid &grid, int polarity, const std::vector<unsigned> &order,
                                const std::vector<unsigned> &reference) {
  requireGrid(grid);
  if (order.size() != grid.size()) throw std::invalid_argument("Sweep order does not match the grid");
  OracleThreshold result;
  if (reference.empty()) return result;
  result.seed = interiorSeed(grid.dimensions, reference);
  const LocalMask mask(grid.dimensions, reference, 0);
  const auto &f = *grid.field;
  const auto n = grid.size();
  UnionFind uf(n);
  std::vector<unsigned> size(n, 0), inside(n, 0);
  std::array<unsigned, 14> roots{};
  const std::uint64_t R = reference.size();
  bool seedInserted = false;
  for (std::size_t position = 0; position < n; ++position) {
    const auto v = order[position];
    const auto count = neighborRoots(grid.dimensions, v, uf, roots, 6);
    unsigned root = v;
    uf.parent[v] = v;
    size[v] = 1, inside[v] = mask.contains(v);
    for (unsigned i = 0; i < count; ++i) {
      const auto merged = uf.unite(root, roots[i]);
      const auto other = merged == root ? roots[i] : root;
      size[merged] += size[other], inside[merged] += inside[other];
      root = merged;
    }
    seedInserted = seedInserted || v == result.seed;
    const float g = float(polarity) * f[v];
    if (!seedInserted || (position + 1 < n && float(polarity) * f[order[position + 1]] == g)) continue;
    const auto s = uf.find(result.seed);
    const double dice = 2.0 * double(inside[s]) / double(R + size[s]);
    if (dice > result.dice) result.dice = dice, result.threshold = g, result.componentSize = size[s], result.overlap = inside[s];
    if (inside[s] == R) break; // Growing further only adds samples outside R.
  }
  return result;
}

std::vector<unsigned> thresholdComponent(const EvaluationGrid &grid, int polarity, unsigned seed, float threshold) {
  requireGrid(grid);
  const auto &f = *grid.field;
  std::vector<unsigned> component;
  if (float(polarity) * f.at(seed) < threshold) return component;
  std::vector<char> seen(f.size(), 0);
  std::deque<unsigned> queue{seed};
  seen[seed] = 1;
  while (!queue.empty()) {
    const auto v = queue.front();
    queue.pop_front();
    component.push_back(v);
    forNeighbors(grid.dimensions, v, [&](unsigned w) {
      if (!seen[w] && float(polarity) * f[w] >= threshold) seen[w] = 1, queue.push_back(w);
    });
  }
  std::sort(component.begin(), component.end());
  return component;
}

double projectionOverlap(glm::ivec3 d, int axis, const std::vector<unsigned> &a, const std::vector<unsigned> &b) {
  const int u = axis == 0 ? 1 : 0, w = axis == 2 ? 1 : 2;
  const auto project = [&](const std::vector<unsigned> &samples) {
    std::vector<std::uint64_t> pixels;
    pixels.reserve(samples.size());
    for (auto v : samples) {
      const auto p = coordinates(d, v);
      pixels.push_back(std::uint64_t(p[w]) * std::uint64_t(d[u]) + std::uint64_t(p[u]));
    }
    std::sort(pixels.begin(), pixels.end());
    pixels.erase(std::unique(pixels.begin(), pixels.end()), pixels.end());
    return pixels;
  };
  const auto pa = project(a), pb = project(b);
  if (pa.empty() || pb.empty()) return 0;
  std::vector<std::uint64_t> common;
  std::set_intersection(pa.begin(), pa.end(), pb.begin(), pb.end(), std::back_inserter(common));
  return double(common.size()) / double(std::min(pa.size(), pb.size()));
}

int alignedVoxelAxis(const glm::mat4 &m, int patientAxis) {
  int best = 0;
  double bestCosine = -1;
  for (int i = 0; i < 3; ++i) {
    const auto column = glm::dvec3(m[i]);
    const double length = glm::length(column);
    const double cosine = length > 0 ? std::abs(column[patientAxis]) / length : 0;
    if (cosine > bestCosine) best = i, bestCosine = cosine;
  }
  return best;
}

DiscoveryResult discoveryRecall(const std::vector<std::vector<double>> &subtreeDice, const std::vector<unsigned> &ranking,
                                unsigned blocks, unsigned k, double threshold, unsigned repeats, unsigned seed) {
  DiscoveryResult result;
  result.k = k;
  if (subtreeDice.empty()) {
    result.recall = result.randomMean = result.randomStd = std::numeric_limits<double>::quiet_NaN();
    return result;
  }
  const auto recall = [&](const std::vector<unsigned> &chosen) {
    unsigned found = 0;
    for (const auto &row : subtreeDice) {
      bool hit = false;
      for (auto b : chosen) hit = hit || row.at(b) >= threshold;
      found += hit;
    }
    return double(found) / double(subtreeDice.size());
  };
  result.recall = recall({ranking.begin(), ranking.begin() + std::min<std::size_t>(k, ranking.size())});
  std::vector<unsigned> pool;
  for (unsigned b = 1; b < blocks; ++b) pool.push_back(b);
  const auto draws = std::min<std::size_t>(k, pool.size());
  std::mt19937 random(seed);
  double sum = 0, squares = 0;
  for (unsigned r = 0; r < repeats; ++r) {
    auto shuffled = pool;
    for (std::size_t i = 0; i < draws; ++i) std::swap(shuffled[i], shuffled[i + random() % (shuffled.size() - i)]);
    const auto value = recall({shuffled.begin(), shuffled.begin() + draws});
    sum += value, squares += value * value;
  }
  result.randomMean = repeats ? sum / repeats : 0;
  result.randomStd = repeats ? std::sqrt(std::max(0.0, squares / repeats - result.randomMean * result.randomMean)) : 0;
  return result;
}

} // namespace topology
