#include "topology/medical/ViewerTrees.hpp"
#include "topology/medical/MedicalTopologyCache.hpp"
#include "topology/medical/ReferenceCase.hpp"
#include "topology/medical/TrilinearCache.hpp"
#include "topology/medical/TrilinearContourTree.hpp"
#include <algorithm>
#include <numeric>
#include <stdexcept>

namespace topology {

const char *viewerTreeKey(ViewerTree tree) {
  switch (tree) {
  case ViewerTree::Trilinear: return "trilinear";
  case ViewerTree::ContourPL: return "contour";
  case ViewerTree::Join: return "merge";
  case ViewerTree::Split: return "split";
  }
  throw std::invalid_argument("Unknown viewer tree");
}

ViewerTree viewerTreeFromKey(const std::string &key) {
  for (const auto tree : {ViewerTree::Trilinear, ViewerTree::ContourPL, ViewerTree::Join, ViewerTree::Split})
    if (key == viewerTreeKey(tree)) return tree;
  throw std::invalid_argument("Expected tree trilinear|contour|merge|split, not " + key);
}

double automaticPrePruningHu(std::size_t samples) { return samples >= 65536 ? 20 : 0; }

std::vector<unsigned> TreeVariant::representatives(unsigned visibleBranches) const {
  return budgetRepresentatives(*hierarchy, measure, visibleBranches);
}

std::vector<unsigned> TreeVariant::expand(std::vector<unsigned> &representative, unsigned branch, unsigned k) const {
  return expandBranch(*hierarchy, measure, representative, branch, k);
}

namespace {
std::string cacheState(bool hit, const std::string &status) {
  if (hit) return "hit";
  if (status.find("disabled") != std::string::npos) return "off";
  if (status.find("saved") != std::string::npos) return "built";
  return status;
}

bool wanted(const std::vector<std::string> &criteria, const std::string &name) {
  return criteria.empty() || std::find(criteria.begin(), criteria.end(), name) != criteria.end();
}

void buildTrilinear(EvaluationTree &result, const std::shared_ptr<const MedicalVolume> &box, TreeConfig config,
                    const std::filesystem::path &cacheDirectory, const std::vector<std::string> &criteria) {
  // The viewer rounds a denoised field to 1 HU before building the exact tree.
  auto analysis = std::make_shared<MedicalVolume>(*box);
  quantizeAnalysisField(*analysis, 1);
  auto cached = cachedTrilinearProductionTree(*analysis, cacheDirectory);
  result.cache = cacheState(cached.hit, cached.status);
  auto tree = std::make_shared<TrilinearContourTree>(std::move(cached.tree));
  result.source = analysis;
  result.trilinear = tree;
  result.field = analysis->density;
  result.nodes = tree->nodes.size();
  using Criterion = TrilinearBranchCriterion;
  const auto variant = [&](const char *name, Criterion construction, Criterion ranking) {
    if (!wanted(criteria, name)) return; // A criterion that is not evaluated is never built.
    auto exploration = std::make_shared<TrilinearExploration>(*tree, *analysis, analysis->density.size(),
                                                              TrilinearBuildOptions{}, construction);
    TreeVariant v;
    v.criterion = name;
    v.formsHierarchy = true;
    v.support = branchSupport(*exploration);
    v.hierarchy = std::shared_ptr<const ContourBranches>(exploration, &exploration->hierarchy);
    v.measure = trilinearMeasure(*exploration, ranking);
    v.exploration = exploration;
    result.variants.push_back(std::move(v));
  };
  if (config == TreeConfig::Controlled) {
    variant("persistence", Criterion::Persistence, Criterion::SampleSupportHypervolume);
    return;
  }
  variant("hypervolume", Criterion::SampleSupportHypervolume, Criterion::SampleSupportHypervolume);
  result.variants.back().viewerDefault = true;
  variant("volume", Criterion::SampleSupportVolume, Criterion::SampleSupportVolume);
  variant("persistence", Criterion::Persistence, Criterion::Persistence);
}

void buildTtk(EvaluationTree &result, const std::shared_ptr<const MedicalVolume> &box, TreeConfig config,
              const std::filesystem::path &cacheDirectory, const std::vector<std::string> &criteria) {
  auto analysis = std::make_shared<MedicalVolume>(*box);
  if (config == TreeConfig::Controlled) quantizeAnalysisField(*analysis, 1);
  const auto organ = cropRectangularVolume(*analysis, VolumeBox{glm::ivec3(0), analysis->dimensions},
                                           ScalarField::Hounsfield);
  if (result.kind != ViewerTree::ContourPL && config == TreeConfig::Viewer)
    result.prePruningHu = automaticPrePruningHu(organ.count);
  const auto mode = result.kind == ViewerTree::ContourPL ? MedicalTopologyMode::ContourTree
      : result.kind == ViewerTree::Split ? MedicalTopologyMode::Split : MedicalTopologyMode::Merge;
  auto cached = cachedMedicalTopology(organ, ScalarField::Hounsfield, mode, 0, 0, cacheDirectory, false,
                                      result.prePruningHu);
  result.cache = cacheState(cached.hit, cached.status);
  auto graph = std::make_shared<Graph>(std::move(cached.graph));
  auto model = std::make_shared<GraphBranchModel>(graphBranchModel(*graph, &organ.scalar));
  result.source = analysis;
  result.field = organ.scalar;
  result.nodes = graph->nodes.size();
  result.graph = graph;
  result.model = model;
  const auto support = branchSupport(*graph, *model, organ.scalar.size());
  const auto variant = [&](const char *name, std::vector<double> measure) {
    if (!wanted(criteria, name)) return;
    TreeVariant v;
    v.criterion = name;
    v.support = support;
    v.hierarchy = model->branches;
    v.measure = std::move(measure);
    result.variants.push_back(std::move(v));
  };
  std::vector<double> persistence;
  for (const auto &branch : model->branches->branches) persistence.push_back(branch.persistence);
  if (config == TreeConfig::Controlled) {
    variant("persistence", model->subtreeHypervolume);
    return;
  }
  variant("hypervolume", model->subtreeHypervolume);
  result.variants.back().viewerDefault = true;
  variant("volume", model->subtreeVolume);
  variant("persistence", std::move(persistence));
}
} // namespace

EvaluationTree buildViewerTree(std::shared_ptr<const MedicalVolume> box, ViewerTree tree, TreeConfig config,
                               const std::filesystem::path &cacheDirectory,
                               const std::vector<std::string> &criteria) {
  if (!box) throw std::invalid_argument("Missing analysis box");
  if (!criteria.empty() && config == TreeConfig::Viewer) {
    for (const auto &name : criteria)
      if (name != "hypervolume" && name != "volume" && name != "persistence")
        throw std::invalid_argument("Unknown branch criterion: " + name);
    if (std::find(criteria.begin(), criteria.end(), "hypervolume") == criteria.end())
      throw std::invalid_argument("The criteria must include hypervolume, the viewer default");
  }
  EvaluationTree result;
  result.kind = tree;
  if (tree == ViewerTree::Trilinear) buildTrilinear(result, box, config, cacheDirectory, criteria);
  else buildTtk(result, box, config, cacheDirectory, criteria);
  return result;
}

void verifySelections(const EvaluationTree &tree, unsigned limit) {
  for (const auto &variant : tree.variants) {
    const auto shown = variant.representatives(64);
    unsigned checked = 0;
    for (unsigned b = 0; b < shown.size() && checked < limit; ++b) {
      if (shown[b] != b || variant.support.parent[b] < 0) continue;
      ++checked;
      const auto fail = [&](const char *what) {
        throw std::runtime_error(std::string("Selection differs from the viewer: ") + what + " of branch " +
                                 std::to_string(b) + " (" + viewerTreeKey(tree.kind) + ", " + variant.criterion + ")");
      };
      if (variant.exploration) {
        if (subtreeSamples(variant.support, b) != variant.exploration->selectNative(b, true)) fail("subtree");
        std::vector<unsigned> own(shown.size());
        std::iota(own.begin(), own.end(), 0u);
        if (blockSamples(variant.support, own, b) != variant.exploration->selectNative(b, false)) fail("branch");
      } else {
        if (blockSamples(variant.support, shown, b) != groupMembers(*tree.graph, *tree.model, shown, b)) fail("block");
        if (double(subtreeSamples(variant.support, b).size()) != tree.model->subtreeVolume[b]) fail("subtree");
      }
    }
  }
}

std::vector<VolumeBox> analysisBoxes(const std::vector<float> &rawHu, glm::ivec3 d, std::size_t maxSamples) {
  if (rawHu.size() != std::size_t(d.x) * d.y * d.z) throw std::invalid_argument("CT size differs from its dimensions");
  glm::ivec2 low(d.x, d.y), high(0);
  for (std::size_t i = 0; i < rawHu.size(); ++i)
    if (rawHu[i] > -500) {
      const glm::ivec2 p(int(i % unsigned(d.x)), int((i / unsigned(d.x)) % unsigned(d.y)));
      low = glm::min(low, p), high = glm::max(high, p + 1);
    }
  if (high.x - low.x < 2 || high.y - low.y < 2) throw std::invalid_argument("The CT has no body above -500 HU");
  const auto area = std::size_t(high.x - low.x) * std::size_t(high.y - low.y);
  if (area * std::size_t(d.z) <= maxSamples) return {{{low, 0}, {high, d.z}}};
  const int length = int(maxSamples / area);
  if (length < 32) throw std::invalid_argument("The box budget holds fewer than 32 slices of the body");
  const int step = length / 2, span = d.z - length;
  const int count = (span + step - 1) / step + 1;
  std::vector<VolumeBox> boxes;
  for (int i = 0; i < count; ++i) {
    const int start = int((long(span) * i) / (count - 1));
    boxes.push_back({{low, start}, {high, start + length}});
  }
  return boxes;
}

std::optional<VolumeBox> sampleBounds(const std::vector<unsigned> &ids, glm::ivec3 d) {
  if (ids.empty()) return std::nullopt;
  glm::ivec3 low(d), high(0);
  for (auto i : ids) {
    const glm::ivec3 p(int(i % unsigned(d.x)), int((i / unsigned(d.x)) % unsigned(d.y)),
                       int(i / (unsigned(d.x) * unsigned(d.y))));
    low = glm::min(low, p), high = glm::max(high, p + 1);
  }
  return VolumeBox{low, high};
}

VolumeBox unionOf(const VolumeBox &a, const VolumeBox &b) {
  return {glm::min(a.low, b.low), glm::max(a.high, b.high)};
}

double insideFraction(const std::vector<unsigned> &sourceIds, glm::ivec3 d, const VolumeBox &box) {
  if (sourceIds.empty()) return 0;
  std::size_t inside = 0;
  for (auto i : sourceIds) {
    const glm::ivec3 p(int(i % unsigned(d.x)), int((i / unsigned(d.x)) % unsigned(d.y)),
                       int(i / (unsigned(d.x) * unsigned(d.y))));
    inside += glm::all(glm::greaterThanEqual(p, box.low)) && glm::all(glm::lessThan(p, box.high));
  }
  return double(inside) / double(sourceIds.size());
}

} // namespace topology
