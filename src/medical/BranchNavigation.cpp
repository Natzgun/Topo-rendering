#include "topology/medical/BranchNavigation.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <stdexcept>

namespace topology {
namespace {
long double rankingScore(const TrilinearBranchMeasures &m, TrilinearBranchCriterion criterion) {
  switch (criterion) {
  case TrilinearBranchCriterion::Persistence: return m.persistenceHu;
  case TrilinearBranchCriterion::SampleSupportVolume: return m.subtreeVolumeMm3;
  case TrilinearBranchCriterion::SampleSupportHypervolume: return m.subtreeHypervolumeHuMm3;
  }
  throw std::invalid_argument("Unknown branch criterion");
}
std::string quoted(const std::string &text) {
  std::string out = "\"";
  for (char c : text) {
    if (c == '"' || c == '\\') out += '\\';
    out += c;
  }
  return out + "\"";
}
} // namespace

bool isContextBranch(const ContourBranches &hierarchy, unsigned branch) {
  return hierarchy.branches.at(branch).parent < 0;
}

double criticalValue(const TrilinearCriticalValue &value) {
  return double(value.a.convert_to<long double>() +
                value.b.convert_to<long double>() * std::sqrt(value.d.convert_to<long double>()));
}

std::pair<double, double> contextValueRange(const TrilinearContourTree &tree, const ContourBranches &hierarchy) {
  double low = INFINITY, high = -INFINITY;
  for (unsigned b = 0; b < hierarchy.branches.size(); ++b) {
    if (!isContextBranch(hierarchy, b)) continue;
    for (auto node : {hierarchy.branches[b].extremum, hierarchy.branches[b].saddle}) {
      const auto value = criticalValue(tree.nodes.at(node).value);
      low = std::min(low, value), high = std::max(high, value);
    }
  }
  return {low, high};
}

std::vector<uint8_t> graphTrunk(const Graph &graph) {
  std::vector<uint8_t> trunk(graph.nodes.size(), 0);
  int low = -1, high = -1;
  for (unsigned i = 0; i < graph.nodes.size(); ++i) {
    if (graph.nodes[i].interval == GraphNode::superarcRegionInterval) continue;
    const float y = graph.nodes[i].position.y;
    if (low < 0 || y < graph.nodes[low].position.y) low = int(i);
    if (high < 0 || y > graph.nodes[high].position.y) high = int(i);
  }
  if (low < 0) return trunk;
  // Breadth-first path from the global minimum to the global maximum (unique in a tree).
  std::vector<std::vector<unsigned>> adjacent(graph.nodes.size());
  for (const auto &e : graph.edges) adjacent[e.from].push_back(e.to), adjacent[e.to].push_back(e.from);
  std::vector<int> previous(graph.nodes.size(), -2);
  std::vector<unsigned> queue{unsigned(low)};
  previous[low] = -1;
  for (std::size_t head = 0; head < queue.size(); ++head)
    for (auto next : adjacent[queue[head]])
      if (previous[next] == -2) previous[next] = int(queue[head]), queue.push_back(next);
  if (previous[high] == -2) return trunk; // Disconnected: no single trunk.
  for (int v = high; v >= 0; v = previous[v]) trunk[v] = 1;
  return trunk;
}

std::pair<double, double> graphTrunkRange(const Graph &graph, const std::vector<uint8_t> &trunk) {
  double low = INFINITY, high = -INFINITY;
  for (unsigned i = 0; i < trunk.size(); ++i)
    if (trunk[i]) {
      const auto &n = graph.nodes[i];
      const bool arc = n.interval == GraphNode::superarcRegionInterval; // Critical points store y only.
      low = std::min<double>(low, arc ? n.lower : n.position.y);
      high = std::max<double>(high, arc ? n.upper : n.position.y);
    }
  return {low, high};
}

std::vector<unsigned> suggestBranches(const TrilinearExploration &exploration,
                                      const std::vector<unsigned> &representative,
                                      TrilinearBranchCriterion ranking, unsigned k) {
  const auto &branches = exploration.hierarchy.branches;
  if (representative.size() != branches.size()) throw std::invalid_argument("Representative map size differs");
  std::vector<unsigned> candidates;
  for (unsigned b = 0; b < branches.size(); ++b)
    if (representative[b] == b && !isContextBranch(exploration.hierarchy, b)) candidates.push_back(b);
  std::stable_sort(candidates.begin(), candidates.end(), [&](unsigned x, unsigned y) {
    return rankingScore(exploration.measures.at(x), ranking) > rankingScore(exploration.measures.at(y), ranking);
  });
  if (candidates.size() > k) candidates.resize(k);
  return candidates;
}

namespace {
// Representatives from a visibility mask: hidden branches inherit their parent's
// representative. Parents follow children in the pruning order, so iterate backwards.
std::vector<unsigned> regroup(const ContourBranches &hierarchy, const std::vector<char> &visible) {
  std::vector<unsigned> result(hierarchy.branches.size());
  for (std::size_t i = result.size(); i-- > 0;) {
    const int parent = hierarchy.branches[i].parent;
    result[i] = parent < 0 || visible[i] ? unsigned(i) : result[parent];
  }
  return result;
}
} // namespace

std::vector<unsigned> budgetRepresentatives(const ContourBranches &hierarchy, const std::vector<double> &measure,
                                            unsigned visibleBranches) {
  const auto &branches = hierarchy.branches;
  if (measure.size() != branches.size()) throw std::invalid_argument("Branch measure size differs");
  std::vector<unsigned> ranked;
  for (unsigned b = 0; b < branches.size(); ++b)
    if (branches[b].parent >= 0) ranked.push_back(b);
  std::stable_sort(ranked.begin(), ranked.end(), [&](unsigned x, unsigned y) { return measure[x] > measure[y]; });
  if (ranked.size() > visibleBranches) ranked.resize(visibleBranches);
  std::vector<char> visible(branches.size(), 0);
  for (auto b : ranked) visible[b] = 1;
  // Subtree measures are monotone, so the top-M set keeps its parents; enforce it anyway.
  for (std::size_t i = branches.size(); i-- > 0;)
    if (visible[i] && branches[i].parent >= 0 && !visible[branches[i].parent] &&
        branches[branches[i].parent].parent >= 0)
      visible[i] = 0;
  return regroup(hierarchy, visible);
}

std::vector<unsigned> expandBranch(const ContourBranches &hierarchy, const std::vector<double> &measure,
                                   std::vector<unsigned> &representative, unsigned branch, unsigned k) {
  const auto &branches = hierarchy.branches;
  if (representative.size() != branches.size() || measure.size() != branches.size() || branch >= branches.size())
    throw std::invalid_argument("Cannot expand a branch outside the hierarchy");
  std::vector<char> visible(branches.size(), 0);
  for (unsigned b = 0; b < branches.size(); ++b) visible[b] = representative[b] == b;
  for (int b = int(branch); b >= 0; b = branches[b].parent) visible[b] = 1; // The expanded branch and its ancestors.
  std::vector<unsigned> hidden;
  for (unsigned b = 0; b < branches.size(); ++b)
    if (branches[b].parent == int(branch) && !visible[b]) hidden.push_back(b);
  std::stable_sort(hidden.begin(), hidden.end(), [&](unsigned x, unsigned y) { return measure[x] > measure[y]; });
  if (hidden.size() > k) hidden.resize(k);
  for (auto b : hidden) visible[b] = 1;
  representative = regroup(hierarchy, visible);
  return hidden;
}

std::vector<double> trilinearMeasure(const TrilinearExploration &exploration, TrilinearBranchCriterion criterion) {
  std::vector<double> measure;
  measure.reserve(exploration.measures.size());
  for (const auto &m : exploration.measures) measure.push_back(double(rankingScore(m, criterion)));
  return measure;
}

std::vector<unsigned> budgetRepresentatives(const TrilinearExploration &exploration,
                                            TrilinearBranchCriterion criterion, unsigned visibleBranches) {
  return budgetRepresentatives(exploration.hierarchy, trilinearMeasure(exploration, criterion), visibleBranches);
}

std::vector<unsigned> expandBranch(const TrilinearExploration &exploration, std::vector<unsigned> &representative,
                                   unsigned branch, TrilinearBranchCriterion criterion, unsigned k) {
  return expandBranch(exploration.hierarchy, trilinearMeasure(exploration, criterion), representative, branch, k);
}

GraphBranchModel graphBranchModel(const Graph &ttk, const std::vector<float> *values) {
  GraphBranchModel model;
  model.criticalOf.assign(ttk.nodes.size(), -1);
  model.edgeOf.assign(ttk.nodes.size(), -1);
  for (unsigned n = 0; n < ttk.nodes.size(); ++n)
    if (ttk.nodes[n].interval != GraphNode::superarcRegionInterval) {
      model.criticalOf[n] = int(model.critical.nodes.size());
      model.ttkOfCritical.push_back(n);
      model.critical.nodes.push_back(ttk.nodes[n]);
    }
  // Each superarc node joins its two critical endpoints (edges critical-superarc-critical).
  std::vector<std::vector<unsigned>> ends(ttk.nodes.size());
  for (const auto &e : ttk.edges) ends[e.from].push_back(e.to), ends[e.to].push_back(e.from);
  for (unsigned n = 0; n < ttk.nodes.size(); ++n) {
    if (ttk.nodes[n].interval != GraphNode::superarcRegionInterval) continue;
    if (ends[n].size() != 2 || model.criticalOf[ends[n][0]] < 0 || model.criticalOf[ends[n][1]] < 0)
      throw std::invalid_argument("A TTK superarc must join exactly two critical points");
    model.edgeOf[n] = int(model.critical.edges.size());
    model.critical.edges.push_back({unsigned(model.criticalOf[ends[n][0]]), unsigned(model.criticalOf[ends[n][1]]), {}});
  }
  try {
    model.branches = std::make_shared<ContourBranches>(model.critical);
  } catch (const std::logic_error &) {
    // Equal values (integer HU) can stall the value-only order. Retry only then with
    // TTK's total order, value then sample index, so other trees keep their branches.
    const auto &critical = model.critical;
    const auto key = [&](unsigned c) {
      const auto &members = ttk.nodes[model.ttkOfCritical[c]].members;
      return std::make_pair(critical.nodes[c].position.y,
                            members.empty() ? model.ttkOfCritical[c] : members.front());
    };
    model.branches = std::make_shared<ContourBranches>(critical,
        [&](unsigned a, unsigned b) {
          return static_cast<long double>(std::abs(critical.nodes[a].position.y - critical.nodes[b].position.y));
        },
        [&](unsigned a, unsigned b) { return key(a) < key(b); });
  }
  const auto &h = *model.branches;
  model.branchOf.resize(ttk.nodes.size());
  model.subtreeVolume.assign(h.branches.size(), 0);
  for (unsigned n = 0; n < ttk.nodes.size(); ++n) {
    model.branchOf[n] = model.edgeOf[n] >= 0 ? h.arcBranch.at(model.edgeOf[n]) : h.nodeBranch.at(model.criticalOf[n]);
    model.subtreeVolume.at(model.branchOf[n]) += double(ttk.nodes[n].members.size());
  }
  // Children precede parents in the pruning order: accumulate own volumes upwards.
  std::vector<double> sum(h.branches.size(), 0);
  if (values)
    for (unsigned n = 0; n < ttk.nodes.size(); ++n)
      for (auto v : ttk.nodes[n].members) sum[model.branchOf[n]] += (*values).at(v);
  for (unsigned b = 0; b < h.branches.size(); ++b)
    if (h.branches[b].parent >= 0) {
      model.subtreeVolume[h.branches[b].parent] += model.subtreeVolume[b];
      sum[h.branches[b].parent] += sum[b];
    }
  if (values) {
    model.subtreeHypervolume.resize(h.branches.size());
    for (unsigned b = 0; b < h.branches.size(); ++b) {
      const double saddle = model.critical.nodes.at(h.branches[b].saddle).position.y;
      // Merge-tree subtrees lie on one side of their saddle, so |sum(f - s)| = sum|f - s|.
      model.subtreeHypervolume[b] = h.branches[b].parent < 0 ? INFINITY
                                                             : std::abs(sum[b] - model.subtreeVolume[b] * saddle);
    }
  }
  return model;
}

std::vector<unsigned> groupMembers(const Graph &ttk, const GraphBranchModel &model,
                                   const std::vector<unsigned> &representative, unsigned group) {
  std::vector<unsigned> members;
  for (unsigned n = 0; n < ttk.nodes.size(); ++n)
    if (representative.at(model.branchOf[n]) == group)
      members.insert(members.end(), ttk.nodes[n].members.begin(), ttk.nodes[n].members.end());
  std::sort(members.begin(), members.end());
  return members;
}

namespace {
BranchSupport supportSkeleton(const ContourBranches &hierarchy) {
  BranchSupport support;
  for (unsigned b = 0; b < hierarchy.branches.size(); ++b) {
    const int parent = hierarchy.branches[b].parent;
    if (parent >= 0 && unsigned(parent) <= b) throw std::invalid_argument("Branch parents must follow their children");
    support.parent.push_back(parent);
  }
  return support;
}
} // namespace

BranchSupport branchSupport(const Graph &ttk, const GraphBranchModel &model, std::size_t samples) {
  auto support = supportSkeleton(*model.branches);
  const auto unowned = unsigned(support.parent.size());
  support.branchOfSample.assign(samples, unowned);
  for (unsigned n = 0; n < ttk.nodes.size(); ++n)
    for (auto v : ttk.nodes[n].members) {
      if (support.branchOfSample.at(v) != unowned) throw std::invalid_argument("A sample belongs to two tree regions");
      support.branchOfSample[v] = model.branchOf.at(n);
    }
  if (std::find(support.branchOfSample.begin(), support.branchOfSample.end(), unowned) != support.branchOfSample.end())
    throw std::invalid_argument("A sample belongs to no tree region");
  return support;
}

BranchSupport branchSupport(const TrilinearExploration &exploration) {
  auto support = supportSkeleton(exploration.hierarchy);
  support.branchOfSample.reserve(exploration.nativeBranch.size());
  for (std::size_t v = 0; v < exploration.nativeBranch.size(); ++v)
    support.branchOfSample.push_back(exploration.nativeBranch[v]);
  return support;
}

std::vector<unsigned> blockSamples(const BranchSupport &support, const std::vector<unsigned> &representative,
                                   unsigned group) {
  if (representative.size() != support.parent.size() || group >= support.parent.size())
    throw std::invalid_argument("Block selection outside the hierarchy");
  std::vector<unsigned> samples;
  for (unsigned v = 0; v < support.branchOfSample.size(); ++v)
    if (representative[support.branchOfSample[v]] == group) samples.push_back(v);
  return samples;
}

std::vector<unsigned> subtreeSamples(const BranchSupport &support, unsigned branch) {
  if (branch >= support.parent.size()) throw std::invalid_argument("Subtree selection outside the hierarchy");
  std::vector<char> inside(support.parent.size(), 0);
  inside[branch] = 1;
  // Parents follow children, so a descending pass reaches each parent first.
  for (std::size_t b = branch; b-- > 0;)
    if (support.parent[b] >= 0 && inside[support.parent[b]]) inside[b] = 1;
  std::vector<unsigned> samples;
  for (unsigned v = 0; v < support.branchOfSample.size(); ++v)
    if (inside[support.branchOfSample[v]]) samples.push_back(v);
  return samples;
}

float branchRibbonWidth(long double volume, long double minVolume, long double maxVolume, float minWidth,
                        float maxWidth) {
  if (!(maxVolume > minVolume) || !(minVolume > 0) || !(volume > 0)) return minWidth;
  const auto t = (std::log(volume) - std::log(minVolume)) / (std::log(maxVolume) - std::log(minVolume));
  return float(minWidth + (maxWidth - minWidth) * std::clamp<long double>(t, 0, 1));
}

std::vector<unsigned> boxToSourceIds(const std::vector<unsigned> &boxIds, glm::ivec3 box, glm::ivec3 offset,
                                     glm::ivec3 source) {
  std::vector<unsigned> ids;
  ids.reserve(boxIds.size());
  for (auto i : boxIds) {
    const glm::ivec3 p(int(i % unsigned(box.x)), int((i / unsigned(box.x)) % unsigned(box.y)),
                       int(i / (unsigned(box.x) * unsigned(box.y))));
    const auto q = p + offset;
    if (glm::any(glm::lessThan(q, glm::ivec3(0))) || glm::any(glm::greaterThanEqual(q, source)) ||
        i >= unsigned(box.x) * unsigned(box.y) * unsigned(box.z))
      throw std::invalid_argument("Box sample outside the source grid");
    ids.push_back((unsigned(q.z) * unsigned(source.y) + unsigned(q.y)) * unsigned(source.x) + unsigned(q.x));
  }
  std::sort(ids.begin(), ids.end());
  ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
  return ids;
}

SubtreeExport exportSubtreeMask(const ResearchSeries &series, const std::vector<unsigned> &sourceIds,
                                const std::filesystem::path &path, const SubtreeExportIdentity &identity) {
  writeResearchMask(series, sourceIds, path);
  auto stem = path.filename().string();
  if (stem.size() > 7 && stem.compare(stem.size() - 7, 7, ".nii.gz") == 0) stem.resize(stem.size() - 7);
  SubtreeExport result{path, path.parent_path() / (stem + ".json"), sourceIds.size()};
  std::ofstream json(result.manifest);
  json << "{\n  \"mask\": " << quoted(path.filename().string()) << ",\n  \"ct\": " << quoted(identity.ctFile)
       << ",\n  \"ct_sha256\": " << quoted(identity.ctSha256)
       << ",\n  \"analysis_field\": " << quoted(identity.analysisField)
       << ",\n  \"criterion\": " << quoted(identity.criterion) << ",\n  \"branch\": " << identity.branch
       << ",\n  \"include_descendants\": " << (identity.includeDescendants ? "true" : "false")
       << ",\n  \"box_offset\": [" << identity.boxOffset.x << ", " << identity.boxOffset.y << ", "
       << identity.boxOffset.z << "],\n  \"box_dimensions\": [" << identity.boxDimensions.x << ", "
       << identity.boxDimensions.y << ", " << identity.boxDimensions.z << "],\n  \"voxels\": " << sourceIds.size()
       << ",\n  \"note\": \"Topology-derived region: a subtree of the contour tree, not a validated anatomical label.\"\n}\n";
  if (!json) throw std::runtime_error("Cannot write " + result.manifest.string());
  return result;
}

} // namespace topology
