// WP5: navigation helpers shared by the viewer (trunk as context, suggestions,
// ribbon width, subtree export). No OpenGL.
#include "topology/medical/BranchNavigation.hpp"
#include "topology/medical/ResearchSeries.hpp"
#include "topology/medical/TrilinearContourTree.hpp"
#include "topology/medical/VolumeTopology.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <unistd.h>

using namespace topology;
namespace fs = std::filesystem;
namespace {
int failures = 0;
void check(bool condition, const std::string &message) {
  if (!condition) {
    ++failures;
    std::cerr << "FAIL: " << message << '\n';
  }
}
MedicalVolume twoBumps() {
  MedicalVolume volume;
  volume.dimensions = {24, 15, 15};
  volume.voxelToPatient = glm::mat4(1.5f);
  volume.voxelToPatient[3] = {-10, 4, 2, 1};
  const auto d = volume.dimensions;
  volume.density.resize(std::size_t(d.x) * d.y * d.z);
  for (int z = 0; z < d.z; ++z)
    for (int y = 0; y < d.y; ++y)
      for (int x = 0; x < d.x; ++x) {
        const glm::vec3 p(x, y, z);
        const auto bump = [&](glm::vec3 c, float h) { return h * std::exp(-glm::dot(p - c, p - c) / 10.f); };
        volume.density[(z * d.y + y) * d.x + x] =
            bump({6, 7, 7}, 100) + bump({17, 7, 7}, 80) + 1e-3f * float(x + 2 * y + 3 * z);
      }
  return volume;
}
// Deterministic rough field: many extrema, so branches nest several levels deep.
MedicalVolume rough() {
  MedicalVolume volume;
  volume.dimensions = {9, 8, 7};
  volume.voxelToPatient = glm::mat4(1);
  const auto d = volume.dimensions;
  for (int z = 0; z < d.z; ++z)
    for (int y = 0; y < d.y; ++y)
      for (int x = 0; x < d.x; ++x)
        volume.density.push_back(float((x * 7919 + y * 4729 + z * 9973 + x * y * z * 31) % 997));
  return volume;
}
// Oracle: samples whose owner is `branch` or descends from it, by walking parents.
std::vector<unsigned> descendantsByWalking(const BranchSupport &support, unsigned branch) {
  std::vector<unsigned> samples;
  for (unsigned v = 0; v < support.branchOfSample.size(); ++v)
    for (int b = int(support.branchOfSample[v]); b >= 0; b = support.parent[b])
      if (unsigned(b) == branch) {
        samples.push_back(v);
        break;
      }
  return samples;
}
bool nested(const BranchSupport &support) {
  for (unsigned b = 0; b < support.parent.size(); ++b)
    if (support.parent[b] >= 0 && support.parent[support.parent[b]] >= 0) return true;
  return false;
}
// Blocks of the displayed branches partition the box; a subtree is its block plus the
// blocks of its displayed descendants.
void checkSelections(const BranchSupport &support, const std::vector<unsigned> &representative,
                     const std::string &name) {
  std::vector<unsigned> covered(support.branchOfSample.size(), 0);
  bool subtrees = true, contained = true;
  for (unsigned b = 0; b < support.parent.size(); ++b) {
    if (representative[b] != b) continue;
    const auto block = blockSamples(support, representative, b);
    for (auto v : block) ++covered[v];
    const auto subtree = subtreeSamples(support, b);
    subtrees = subtrees && subtree == descendantsByWalking(support, b);
    contained = contained && std::includes(subtree.begin(), subtree.end(), block.begin(), block.end());
  }
  check(std::all_of(covered.begin(), covered.end(), [](auto n) { return n == 1; }),
        name + "displayed blocks cover every sample exactly once");
  check(subtrees, name + "a subtree is the branch and all its descendants");
  check(contained, name + "a subtree contains its displayed block");
}
// Integer HU produce many equal values; every TTK tree must still form branches.
void tiedValueTests() {
  bool grouped = true;
  for (unsigned seed = 1; seed <= 6; ++seed) {
    MedicalVolume volume;
    volume.dimensions = {20, 18, 16};
    std::mt19937 random(seed);
    for (int i = 0; i < 20 * 18 * 16; ++i) volume.density.push_back(float(random() % (4 + 3 * seed)));
    const auto box = cropRectangularVolume(volume, VolumeBox{glm::ivec3(0), volume.dimensions}, ScalarField::Hounsfield);
    for (const auto &ttk : {volumeMergeTree(box, false), volumeMergeTree(box, true), volumeContourTreePL(box)})
      try {
        const auto model = graphBranchModel(ttk, &box.scalar);
        branchSupport(ttk, model, box.scalar.size());
      } catch (const std::logic_error &e) {
        grouped = false;
        std::cerr << "seed " << seed << ": " << e.what() << '\n';
      }
  }
  check(grouped, "every TTK tree forms branches on fields with tied values");
}
void sharedSelectionTests() {
  const auto volume = rough();
  const auto box = cropRectangularVolume(volume, VolumeBox{glm::ivec3(0), volume.dimensions}, ScalarField::Hounsfield);
  const std::pair<const char *, Graph> trees[]{{"join: ", volumeMergeTree(box, false)},
                                              {"split: ", volumeMergeTree(box, true)},
                                              {"PL contour: ", volumeContourTreePL(box)}};
  for (const auto &[label, ttk] : trees) {
    const std::string name = label;
    const auto model = graphBranchModel(ttk, &box.scalar);
    const auto support = branchSupport(ttk, model, box.scalar.size());
    check(support.branchOfSample.size() == box.scalar.size() &&
              support.parent.size() == model.branches->branches.size(),
          name + "support spans the box and the hierarchy");
    check(nested(support), name + "the fixture has nested branches");
    for (const unsigned budget : {0u, 3u, 1000000u}) {
      const auto shown = budgetRepresentatives(*model.branches, model.subtreeVolume, budget);
      bool viewer = true;
      for (unsigned b = 0; b < support.parent.size(); ++b)
        if (shown[b] == b) viewer = viewer && blockSamples(support, shown, b) == groupMembers(ttk, model, shown, b);
      check(viewer, name + "a block is exactly what the viewer colours");
      checkSelections(support, shown, name);
    }
    bool volumes = true;
    for (unsigned b = 0; b < support.parent.size(); ++b)
      volumes = volumes && double(subtreeSamples(support, b).size()) == model.subtreeVolume[b];
    check(volumes, name + "subtree size matches the measure that ranks branches");
    bool rejected = false;
    try { branchSupport(ttk, model, box.scalar.size() + 1); } catch (const std::invalid_argument &) { rejected = true; }
    check(rejected, name + "a sample without an owner is rejected");
  }

  const auto tree = trilinearProductionTree(volume);
  const TrilinearExploration exploration(tree, volume, volume.density.size());
  const auto support = branchSupport(exploration);
  check(nested(support), "trilinear: the fixture has nested branches");
  std::vector<unsigned> own(support.parent.size());
  std::iota(own.begin(), own.end(), 0u);
  bool exported = true;
  for (unsigned b = 0; b < own.size(); ++b)
    exported = exported && subtreeSamples(support, b) == exploration.selectNative(b, true) &&
               blockSamples(support, own, b) == exploration.selectNative(b, false);
  check(exported, "trilinear: subtree and ungrouped block match the exported selections");
  checkSelections(support, budgetRepresentatives(exploration, TrilinearBranchCriterion::SampleSupportVolume, 3),
                  "trilinear: ");
  bool rejected = false;
  try { subtreeSamples(support, unsigned(support.parent.size())); } catch (const std::invalid_argument &) { rejected = true; }
  check(rejected, "an unknown branch is rejected");
}
} // namespace

int main() {
  const auto volume = twoBumps();
  const auto tree = trilinearProductionTree(volume);
  const TrilinearExploration exploration(tree, volume, volume.density.size());
  const auto &branches = exploration.hierarchy.branches;
  unsigned roots = 0;
  for (unsigned b = 0; b < branches.size(); ++b) roots += isContextBranch(exploration.hierarchy, b);
  check(roots == 1 && isContextBranch(exploration.hierarchy, 0) == (branches[0].parent < 0),
        "exactly one trunk (root branch) is context");
  const auto range = contextValueRange(tree, exploration.hierarchy);
  check(range.first < 0.5 && range.second > 99.5, "the trunk spans the full value range of the field");

  // Suggestions: representatives only, never the trunk, deterministic and ranked.
  std::vector<unsigned> all(branches.size());
  for (unsigned b = 0; b < all.size(); ++b) all[b] = b;
  const auto byVolume = suggestBranches(exploration, all, TrilinearBranchCriterion::SampleSupportVolume, 5);
  const auto again = suggestBranches(exploration, all, TrilinearBranchCriterion::SampleSupportVolume, 5);
  check(!byVolume.empty() && byVolume == again, "suggestions are deterministic");
  bool ranked = true, trunkFree = true;
  for (std::size_t i = 0; i < byVolume.size(); ++i) {
    trunkFree = trunkFree && !isContextBranch(exploration.hierarchy, byVolume[i]);
    if (i) ranked = ranked && exploration.measures[byVolume[i - 1]].subtreeVolumeMm3 >=
                                  exploration.measures[byVolume[i]].subtreeVolumeMm3;
  }
  check(trunkFree && ranked, "suggestions exclude the trunk and are ranked by subtree volume");
  const auto lowPeak = exploration.nativeBranch.at((7 * 15 + 7) * 24 + 17);
  check(byVolume.front() == lowPeak, "the low peak is the largest non-trunk subtree");
  std::vector<unsigned> grouped(branches.size(), 0); // Everything grouped under branch 0.
  for (unsigned b = 0; b < grouped.size(); ++b) grouped[b] = isContextBranch(exploration.hierarchy, b) ? b : unsigned(
      [&] { int r = int(b); while (branches[r].parent >= 0) r = branches[r].parent; return r; }());
  check(suggestBranches(exploration, grouped, TrilinearBranchCriterion::Persistence, 5).empty(),
        "only displayed representatives are suggested");

  // Visible-branch budget by measure (not persistence) and local expansion.
  const auto criterion = TrilinearBranchCriterion::SampleSupportVolume;
  const auto visibleOf = [&](const std::vector<unsigned> &rep) {
    std::vector<unsigned> visible;
    for (unsigned b = 0; b < rep.size(); ++b)
      if (rep[b] == b && !isContextBranch(exploration.hierarchy, b)) visible.push_back(b);
    return visible;
  };
  const auto closed = [&](const std::vector<unsigned> &rep) {
    for (unsigned b = 0; b < rep.size(); ++b) {
      if (rep[b] != b) continue;
      const int parent = branches[b].parent;
      if (parent >= 0 && rep[parent] != unsigned(parent)) return false;
    }
    return true;
  };
  const auto none = budgetRepresentatives(exploration, criterion, 0);
  check(visibleOf(none).empty() && closed(none), "budget 0 groups everything into the trunk");
  const auto everything = budgetRepresentatives(exploration, criterion, 1000000);
  check(visibleOf(everything).size() + roots == branches.size(), "a large budget shows every branch");
  const auto one = budgetRepresentatives(exploration, criterion, 1);
  check(visibleOf(one) == std::vector<unsigned>{lowPeak} && closed(one),
        "budget 1 keeps the branch with the largest subtree volume (the low peak)");
  auto expanded = none;
  const auto opened = expandBranch(exploration, expanded, unsigned(std::find_if(branches.begin(), branches.end(),
      [](const ContourBranch &b) { return b.parent < 0; }) - branches.begin()), criterion, 1);
  check(opened == std::vector<unsigned>{lowPeak} && visibleOf(expanded) == opened && closed(expanded),
        "expanding the trunk reveals its largest child without changing the rest");
  const auto again2 = expandBranch(exploration, expanded, lowPeak, criterion, 5);
  bool children = true;
  for (auto b : again2) children = children && branches[b].parent == int(lowPeak);
  check(children && closed(expanded), "expanding a branch reveals only its own children");

  // Ribbon width: monotone in log(volume), clamped to [min, max].
  const float w0 = branchRibbonWidth(10, 10, 1e6), w1 = branchRibbonWidth(1e3, 10, 1e6),
              w2 = branchRibbonWidth(1e6, 10, 1e6), wOut = branchRibbonWidth(1e9, 10, 1e6);
  check(w0 == 2.f && w2 == 10.f && w0 < w1 && w1 < w2 && wOut == 10.f, "ribbon width is monotone and bounded");
  check(std::abs(w1 - 5.2f) < 1e-4f, "ribbon width is logarithmic in volume (2 + 8 * 2/5)");
  check(branchRibbonWidth(5, 5, 5) == 2.f, "degenerate range uses the minimum width");

  // Box -> source IDs and NIfTI export round trip.
  const glm::ivec3 source{10, 9, 8}, offset{2, 3, 1}, box{4, 3, 2};
  const auto ids = boxToSourceIds({0, 5, 23}, box, offset, source);
  check(ids == std::vector<unsigned>{(1 * 9 + 3) * 10 + 2, (1 * 9 + 4) * 10 + 3, (2 * 9 + 5) * 10 + 5},
        "box indices map to sorted source IDs");
  const auto root = fs::temp_directory_path() / ("branch-export-" + std::to_string(::getpid()));
  fs::create_directories(root);
  ResearchSeries series{ResearchSequence::Ct, {}, root / "ct.nii.gz", source, volume.voxelToPatient,
                        std::vector<float>(std::size_t(source.x) * source.y * source.z, 0.f)};
  SubtreeExportIdentity identity;
  identity.ctFile = "ct.nii.gz";
  identity.analysisField = "field-gauss1.nii.gz";
  identity.branch = 7;
  identity.criterion = "persistence";
  const auto written = exportSubtreeMask(series, ids, root / "subtree.nii.gz", identity);
  const auto reloaded = loadResearchLabels(series, written.mask);
  std::vector<unsigned> back;
  for (unsigned i = 0; i < reloaded.size(); ++i)
    if (reloaded[i]) back.push_back(i);
  check(back == ids, "exported subtree reloads with the same source IDs and affine");
  std::ifstream manifest(written.manifest);
  std::stringstream text;
  text << manifest.rdbuf();
  for (const char *needle : {"\"branch\": 7", "\"voxels\": 3", "field-gauss1.nii.gz", "\"criterion\": \"persistence\"",
                             "\"include_descendants\": true"})
    check(text.str().find(needle) != std::string::npos, std::string("manifest records ") + needle);
  fs::remove_all(root);

  // TTK graphs (merge/split/contour): critical nodes plus "superarc region" nodes.
  // Join tree: minima 0 (-800) and 1 (-400) merge at saddle 2 (-100), then the root
  // arc rises to the maximum 3 (1200). The trunk is the min..max path: 0, a02, 2, a23, 3.
  Graph graph;
  const auto critical = [&](float y) {
    GraphNode n; n.position.y = y; graph.nodes.push_back(n); // TTK critical nodes: value in y only.
    return unsigned(graph.nodes.size() - 1);
  };
  const auto arc = [&](unsigned from, unsigned to) {
    GraphNode n; n.interval = GraphNode::superarcRegionInterval;
    n.lower = graph.nodes[from].position.y, n.upper = graph.nodes[to].position.y;
    n.position.y = .5f * (n.lower + n.upper);
    graph.nodes.push_back(n);
    const auto id = unsigned(graph.nodes.size() - 1);
    graph.edges.push_back({from, id, {}});
    graph.edges.push_back({id, to, {}});
    return id;
  };
  const auto m0 = critical(-800), m1 = critical(-400), s2 = critical(-100), x3 = critical(1200);
  const auto a02 = arc(m0, s2), a12 = arc(m1, s2), a23 = arc(s2, x3);
  const auto trunk = graphTrunk(graph);
  check(trunk.size() == graph.nodes.size() && trunk[m0] && trunk[a02] && trunk[s2] && trunk[a23] && trunk[x3] &&
            !trunk[m1] && !trunk[a12],
        "graph trunk is the path between the global minimum and maximum");
  const auto graphRange = graphTrunkRange(graph, trunk);
  check(graphRange.first == -800 && graphRange.second == 1200, "graph trunk value range");
  check(graphTrunk(Graph{}).empty(), "an empty graph has no trunk");

  // Real TTK trees on the two-bump phantom: the trunk holds most of the volume
  // (the bug: one click selected ~3 M of 3.8 M voxels), the secondary peak does not.
  const auto whole = cropRectangularVolume(volume, VolumeBox{glm::ivec3(0), volume.dimensions}, ScalarField::Hounsfield);
  for (const bool split : {true, false}) {
    const auto ttk = volumeMergeTree(whole, split);
    const auto flags = graphTrunk(ttk);
    std::size_t inTrunk = 0, outsideRegions = 0;
    for (unsigned i = 0; i < ttk.nodes.size(); ++i) {
      if (flags[i]) inTrunk += ttk.nodes[i].members.size();
      else if (ttk.nodes[i].interval == GraphNode::superarcRegionInterval) ++outsideRegions;
    }
    check(inTrunk * 2 > whole.count, std::string(split ? "split" : "join") + " tree: the trunk holds most samples");
    if (split) check(outsideRegions >= 1, "split tree: the secondary peak stays selectable outside the trunk");
  }

  // Same display hierarchy for TTK trees: branches over the critical graph, subtree
  // volume from superarc members, budget and expansion as in the trilinear viewer.
  for (const bool split : {true, false}) {
    const auto name = std::string(split ? "split" : "join") + " tree: ";
    const auto ttk = volumeMergeTree(whole, split);
    const auto model = graphBranchModel(ttk, &whole.scalar);
    const auto &h = model.branches->branches;
    bool assigned = model.branchOf.size() == ttk.nodes.size();
    for (auto b : model.branchOf) assigned = assigned && b < h.size();
    check(assigned, name + "every TTK node belongs to a branch");
    unsigned root = 0;
    for (unsigned b = 0; b < h.size(); ++b) if (h[b].parent < 0) root = b;
    check(model.subtreeVolume.at(root) == double(whole.count), name + "the root subtree holds every sample");
    const auto collapsed = budgetRepresentatives(*model.branches, model.subtreeVolume, 0);
    check(groupMembers(ttk, model, collapsed, root).size() == whole.count,
          name + "with nothing visible, the trunk group is the whole volume");
    const auto all = budgetRepresentatives(*model.branches, model.subtreeVolume, 1000000);
    bool exact = true;
    for (unsigned b = 0; b < h.size(); ++b) {
      if (h[b].parent < 0) continue;
      std::vector<unsigned> own;
      for (unsigned n = 0; n < ttk.nodes.size(); ++n)
        if (model.branchOf[n] == b) own.insert(own.end(), ttk.nodes[n].members.begin(), ttk.nodes[n].members.end());
      std::sort(own.begin(), own.end());
      exact = exact && groupMembers(ttk, model, all, b) == own;
    }
    check(exact, name + "with every branch visible, a group is exactly its own regions");
    // Hypervolume: sum over the subtree of |f - saddle|, so contrast (not size) ranks branches.
    bool hyper = model.subtreeHypervolume.size() == h.size();
    for (unsigned b = 0; b < h.size() && hyper; ++b) {
      if (h[b].parent < 0) continue;
      const double saddle = model.critical.nodes.at(h[b].saddle).position.y;
      std::vector<unsigned> subtree;
      for (unsigned n = 0; n < ttk.nodes.size(); ++n) {
        int c = int(model.branchOf[n]);
        while (c >= 0 && c != int(b)) c = h[c].parent;
        if (c == int(b)) subtree.insert(subtree.end(), ttk.nodes[n].members.begin(), ttk.nodes[n].members.end());
      }
      double expected = 0;
      for (auto v : subtree) expected += whole.scalar[v] - saddle;
      hyper = std::abs(std::abs(expected) - model.subtreeHypervolume[b]) <= 1e-6 * (1 + std::abs(expected));
    }
    check(hyper, name + "subtree hypervolume is |sum(f - saddle)| over the subtree");
    if (h.size() > 1) {
      const auto one = budgetRepresentatives(*model.branches, model.subtreeVolume, 1);
      unsigned largest = root == 0 ? 1 : 0;
      for (unsigned b = 0; b < h.size(); ++b)
        if (h[b].parent >= 0 && model.subtreeVolume[b] > model.subtreeVolume[largest]) largest = b;
      check(one[largest] == largest, name + "budget 1 shows the largest subtree");
      auto opened = collapsed;
      const auto revealed = expandBranch(*model.branches, model.subtreeVolume, opened, root, 1);
      check(revealed.size() == 1 && opened[revealed[0]] == revealed[0], name + "expanding the trunk reveals a child");
    }
  }

  sharedSelectionTests();
  tiedValueTests();

  if (failures) return 1;
  std::cout << "PASS branch navigation: context trunk, suggestions, ribbon width, subtree export\n";
  return 0;
}
