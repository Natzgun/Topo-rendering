#pragma once
// Batch evaluation of discrete merge trees against reference masks (WP3 of
// docs/plan-implementacion.md). CPU only, 6-connectivity, no OpenGL.
//
// Every function works on the oriented field g = polarity * f, so polarity +1
// is the superlevel (split) tree of f and polarity -1 the sublevel (join) tree.
// The sweep visits samples by (g descending, index ascending): ties are broken
// by simulation of simplicity on the sample index.
#include <glm/glm.hpp>
#include <bitset>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace topology {

struct EvaluationGrid {
  glm::ivec3 dimensions{};
  const std::vector<float> *field = nullptr; // f, x fastest.
  std::size_t size() const { return std::size_t(dimensions.x) * dimensions.y * dimensions.z; }
};

// ---------------------------------------------------------------- merge tree
constexpr unsigned noArc = std::numeric_limits<unsigned>::max();
constexpr std::size_t maxPassStructures = 128;

struct MergeArc {
  unsigned top = 0;         // Extremum (leaf) or saddle sample that starts the arc.
  float topValue = 0;       // g at top.
  unsigned topPosition = 0; // Sweep position of top.
  unsigned bottom = noArc;  // Saddle sample that ends the arc (noArc for the root arc).
  float bottomValue = 0;
  unsigned bottomPosition = std::numeric_limits<unsigned>::max();
  unsigned firstChild = 0, childCount = 0; // Span in MergeTree::children.
  std::uint64_t count = 0;  // Samples owned by this arc (exclusive).
  double sum = 0;           // Sum of g over those samples.
};

struct MergeTree {
  int polarity = 1;
  EvaluationGrid grid;
  std::vector<unsigned> order;   // Sweep order (sample IDs).
  std::vector<unsigned> arcOf;   // Arc owning each sample when it was inserted.
  std::vector<MergeArc> arcs;    // In creation (sweep) order; the last one is the root arc.
  std::vector<unsigned> children;
  unsigned maxima = 0, saddles = 0;
  // Pass values between structure cores, in g: the sweep value at which a core
  // sample of A and one of B first share a component. NaN if never connected.
  std::vector<float> pass; // K x K, row-major; empty without cores.
  // Bulk separability (robust to bright vessels or cortex inside masks):
  // coherence[k] is the sweep value at which one component first holds at least
  // half of core k; majorityPass is the value at which one component first holds
  // at least half of both cores. s = min(coherence) - majorityPass >= 0, and 0
  // means no barrier below the level where both bulks exist.
  std::vector<float> majorityPass, coherence;
  std::size_t passStructures = 0;
  float majorityPassBetween(std::size_t a, std::size_t b) const { return majorityPass.at(a * passStructures + b); }
  float g(unsigned sample) const { return float(polarity) * (*grid.field)[sample]; }
  float passBetween(std::size_t a, std::size_t b) const { return pass.at(a * passStructures + b); }
};

// cores[k] are sorted sample IDs (at most maxPassStructures entries).
// connectivity: 6 (face neighbours) or 14 (the Freudenthal triangulation of TTK trees).
MergeTree buildMergeTree(const EvaluationGrid &grid, int polarity,
                         const std::vector<std::vector<unsigned>> &cores = {}, int connectivity = 6);
// Sweep order only (g descending, index ascending).
std::vector<unsigned> sweepOrder(const EvaluationGrid &grid, int polarity);

// ------------------------------------------------------------ branch hierarchy
enum class BranchCriterion { Persistence, Volume, Hypervolume };
const char *branchCriterionName(BranchCriterion criterion);

struct EvaluationBranch {
  unsigned extremum = 0;
  float birth = 0, death = 0; // g at the extremum and at the saddle where it dies.
  int parent = -1;            // Surviving branch at its death; -1 for the root.
  double measure = 0;         // Criterion at death (infinity for the root).
  unsigned deathPosition = std::numeric_limits<unsigned>::max();
  std::uint64_t subtreeCount = 0; // Samples of the subtree region at death.
  double persistence() const { return double(birth) - death; }
};
struct BranchHierarchy {
  BranchCriterion criterion = BranchCriterion::Persistence;
  std::vector<unsigned> branchOfArc;
  std::vector<EvaluationBranch> branches;
  unsigned root = 0;
  std::vector<unsigned> ranking; // Non-root branches: measure desc, later death first, id asc.
  std::vector<unsigned> byDeath; // All branches, latest death first (root first).
  unsigned owner(const MergeTree &tree, unsigned sample) const { return branchOfArc[tree.arcOf[sample]]; }
};
// Elder rule by criterion: when components merge at saddle s, the survivor has
// the highest extremum (persistence), most samples (volume) or largest
// sum(g - s) (hypervolume). Ties: smaller extremum index.
BranchHierarchy branchHierarchy(const MergeTree &tree, BranchCriterion criterion);

// Blocks at level M: the root plus the M highest-ranked branches survive; every
// pruned branch joins the block of its nearest surviving ancestor. Blocks are a
// disjoint partition of the grid. Block 0 is the root (the trunk/context).
struct BlockLevel {
  unsigned requested = 0;            // M.
  double tau = 0;                    // Measure of the last kept branch (inf when none).
  std::vector<unsigned> keptBranches; // Dense block index -> branch.
  std::vector<unsigned> blockOfBranch;
  std::vector<int> parentBlock;      // -1 for the root block.
  std::vector<std::uint64_t> size;   // Samples per block.
  std::vector<unsigned> postorder;   // Blocks with children before parents.
  unsigned block(const MergeTree &tree, const BranchHierarchy &h, unsigned sample) const {
    return blockOfBranch[h.owner(tree, sample)];
  }
};
BlockLevel blocksAtLevel(const MergeTree &tree, const BranchHierarchy &hierarchy, unsigned M);
// Samples in each kept block plus its kept descendants (the subtree region).
std::vector<std::uint64_t> subtreeSizes(const BlockLevel &level);

// ------------------------------------------------------------ Dice measures
struct PrefixCeiling {
  double dice = 0;
  unsigned k = 0;               // Shortest optimal prefix.
  std::vector<unsigned> chosen; // Block indices in that prefix.
};
// max over prefixes ordered by t/n (desc; ties by index) of 2 sum t / (R + sum n),
// including the empty prefix. Equals the best subset of blocks.
PrefixCeiling prefixDiceCeiling(const std::vector<std::uint64_t> &t, const std::vector<std::uint64_t> &n,
                                std::uint64_t referenceSize);

struct StructureAtLevel {
  PrefixCeiling ceiling;
  double bestSubtree = 0;    // Best single kept subtree (block plus kept descendants).
  unsigned bestSubtreeBlock = 0;
  std::vector<std::uint64_t> t; // |block ∩ R| per block.
  std::vector<double> subtreeDice; // Per block.
};
StructureAtLevel evaluateStructure(const MergeTree &tree, const BranchHierarchy &hierarchy,
                                   const BlockLevel &level, const std::vector<unsigned> &reference);
// |M ∩ B| / |B| for the blocks of a ceiling mask.
double ceilingLeak(const MergeTree &tree, const BranchHierarchy &hierarchy, const BlockLevel &level,
                   const std::vector<unsigned> &chosenBlocks, const std::vector<unsigned> &other);

// Sorted samples of the given blocks, and of a kept block plus its kept descendants.
std::vector<unsigned> samplesInBlocks(const MergeTree &tree, const BranchHierarchy &hierarchy, const BlockLevel &level,
                                      const std::vector<unsigned> &blocks);
std::vector<unsigned> samplesInSubtree(const MergeTree &tree, const BranchHierarchy &hierarchy, const BlockLevel &level,
                                       unsigned block);

// ------------------------------------------------------------ structure profile
struct StructureProfile {
  std::size_t voxels = 0, coreVoxels = 0, shellVoxels = 0;
  double medianCore = 0, q25Core = 0, medianShell = 0; // In f (not oriented).
  int polarity = 1; // sign(median core - median shell); +1 on ties.
  std::string status = "ok";
  bool evaluable() const { return status == "ok"; }
};
// Core: samples of R whose six neighbours are in R (grid border excluded).
std::vector<unsigned> erodeCore(glm::ivec3 dimensions, const std::vector<unsigned> &reference);
// Shell: samples outside R within 6-connected distance 3 of R.
std::vector<unsigned> outerShell(glm::ivec3 dimensions, const std::vector<unsigned> &reference,
                                 unsigned width = 3);
StructureProfile profileStructure(const EvaluationGrid &grid, const std::vector<unsigned> &reference);
// Quantile of f (oriented by polarity) over samples, by nth_element on the lower index.
double orientedQuantile(const EvaluationGrid &grid, int polarity, const std::vector<unsigned> &samples, double q);

// ------------------------------------------------------------ oracle threshold
struct OracleThreshold {
  double dice = 0;
  float threshold = 0;            // In g: the component of {g >= threshold} with the seed.
  unsigned seed = 0;
  std::uint64_t componentSize = 0, overlap = 0;
};
// Deepest sample of R (6-connected BFS distance to the outside); ties: smallest ID.
unsigned interiorSeed(glm::ivec3 dimensions, const std::vector<unsigned> &reference);
OracleThreshold oracleThreshold(const EvaluationGrid &grid, int polarity, const std::vector<unsigned> &order,
                                const std::vector<unsigned> &reference);

// Sorted component of {g >= threshold} (6-connected) that contains seed.
std::vector<unsigned> thresholdComponent(const EvaluationGrid &grid, int polarity, unsigned seed, float threshold);

// ------------------------------------------------------------ projections
// Fraction |proj A ∩ proj B| / min(|proj A|, |proj B|) along voxel axis `axis`.
double projectionOverlap(glm::ivec3 dimensions, int axis, const std::vector<unsigned> &a,
                         const std::vector<unsigned> &b);
// Voxel axis most aligned with the patient axis (0 = x/lateral, 1 = y/AP in RAS).
int alignedVoxelAxis(const glm::mat4 &voxelToPatient, int patientAxis);

// ------------------------------------------------------------ discovery
struct DiscoveryResult {
  unsigned k = 0;
  double recall = 0;            // Fraction of structures with Dice >= threshold in some suggestion.
  double randomMean = 0, randomStd = 0;
};
// subtreeDice[s][b]: Dice of block b's subtree with structure s. Suggestions are
// the first k non-root blocks of `ranking`. The random baseline draws k distinct
// non-root blocks `repeats` times with a fixed mt19937 seed.
DiscoveryResult discoveryRecall(const std::vector<std::vector<double>> &subtreeDice,
                                const std::vector<unsigned> &ranking, unsigned blocks, unsigned k,
                                double threshold = .5, unsigned repeats = 100, unsigned seed = 12345);

} // namespace topology
