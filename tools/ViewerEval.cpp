// viewer_eval: the tests of docs/plan-pruebas.md on the four trees of the viewer.
// One process evaluates one (case, field, tree, configuration), so build time and
// peak memory belong to it. Reference masks only score selections.
#include "topology/medical/BranchMetrics.hpp"
#include "topology/medical/ReferenceCase.hpp"
#include "topology/medical/ResearchSeries.hpp"
#include "topology/medical/TopologyEvaluation.hpp"
#include "topology/medical/ViewerTrees.hpp"
#include <sys/resource.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>

using namespace topology;
namespace fs = std::filesystem;
namespace {
constexpr unsigned allBranches = std::numeric_limits<unsigned>::max();
constexpr unsigned expansionLevel = 64, expansionChildren = 16, verifiedBranches = 40;
constexpr double minInside = .95, pairMedianHu = 30, pairOverlap = .1, maxLeak = .1, separationDice = .7;
const std::vector<unsigned> levels{16, 64, 256, allBranches};

struct Options {
  fs::path ct, segmentations, out, treeCache;
  std::optional<fs::path> field;
  std::vector<std::string> structures;
  std::vector<std::string> criteria;
  std::string tree, config = "viewer", boxMode = "ct", caseId, fieldName = "raw", commit = "unknown";
  std::size_t boxSamples = 13500000;
  double sigmaHat = std::numeric_limits<double>::quiet_NaN();
  bool listBoxes = false, assumeMm = false;
};

std::string join(const std::vector<std::string> &parts) {
  std::string text;
  for (const auto &part : parts) text += (text.empty() ? "" : ",") + part;
  return text;
}

std::vector<std::string> split(const std::string &text, char separator) {
  std::vector<std::string> parts;
  std::stringstream stream(text);
  for (std::string part; std::getline(stream, part, separator);)
    if (!part.empty()) parts.push_back(part);
  return parts;
}
std::string num(double value) {
  if (std::isnan(value)) return "";
  char buffer[64];
  std::snprintf(buffer, sizeof buffer, "%.10g", value);
  return buffer;
}
std::string levelText(unsigned level) { return level == allBranches ? "all" : std::to_string(level); }

// CSV addressed by column name; unset columns stay empty.
class Table {
public:
  explicit Table(const std::string &columns) : columns_(split(columns, ',')), text_(columns + '\n') {}
  class Row {
  public:
    explicit Row(Table &table) : table_(table), values_(table.columns_.size()) {}
    Row &set(const std::string &column, const std::string &value) {
      const auto it = std::find(table_.columns_.begin(), table_.columns_.end(), column);
      if (it == table_.columns_.end()) throw std::logic_error("Unknown CSV column " + column);
      std::string cell = value;
      std::replace(cell.begin(), cell.end(), ',', ';');
      values_[std::size_t(it - table_.columns_.begin())] = cell;
      return *this;
    }
    Row &set(const std::string &column, double value) { return set(column, num(value)); }
    void write() {
      for (std::size_t i = 0; i < values_.size(); ++i) table_.text_ += (i ? "," : "") + values_[i];
      table_.text_ += '\n';
    }

  private:
    Table &table_;
    std::vector<std::string> values_;
  };
  Row row() { return Row(*this); }
  void save(const fs::path &path) const {
    std::ofstream output(path, std::ios::binary);
    output << text_;
    if (!output) throw std::runtime_error("Cannot write " + path.string());
  }

private:
  std::vector<std::string> columns_;
  std::string text_;
};

Options parse(int argc, char **argv) {
  Options o;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    const auto value = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("Missing value for " + a);
      return argv[++i];
    };
    if (a == "--case") {
      const fs::path dir = value();
      o.ct = dir / "ct.nii.gz", o.segmentations = dir / "segmentations";
      if (o.caseId.empty()) o.caseId = dir.filename().string();
      o.assumeMm = true; // TotalSegmentator v2 headers leave xyzt_units unset.
    } else if (a == "--structures") o.structures = split(value(), ',');
    else if (a == "--analysis-field") o.field = fs::path(value());
    else if (a == "--field-name") o.fieldName = value();
    else if (a == "--tree") o.tree = value();
    else if (a == "--config") o.config = value();
    else if (a == "--box") o.boxMode = value();
    else if (a == "--criteria") o.criteria = split(value(), ',');
    else if (a == "--box-samples") o.boxSamples = std::stoull(value());
    else if (a == "--sigma-hat") o.sigmaHat = std::stod(value());
    else if (a == "--case-id") o.caseId = value();
    else if (a == "--commit") o.commit = value();
    else if (a == "--list-boxes") o.listBoxes = true;
    else if (a == "--out") o.out = value();
    else if (a == "--tree-cache") o.treeCache = value();
    else if (a == "--help") {
      std::cout << "viewer_eval --case DIR --tree trilinear|contour|merge|split|baselines --out DIR\n"
                   "  --structures a,b,...      Reference masks (default: all)\n"
                   "  --analysis-field F --field-name NAME --sigma-hat HU\n"
                   "  --config viewer|controlled\n"
                   "  --box ct|structures       ct: body boxes from the CT (default); structures: one box\n"
                   "                            holding every evaluated structure (defined by the masks)\n"
                   "  --criteria a,b,...        Branch criteria to build and score: hypervolume (required),\n"
                   "                            volume, persistence (default: all three)\n"
                   "  --box-samples N           Largest analysis box for --box ct (default 13500000)\n"
                   "  --tree-cache DIR          Persist and reuse the trees\n"
                   "  --list-boxes              Print the CT-only boxes and exit\n";
      std::exit(0);
    } else throw std::invalid_argument("Unknown option: " + a);
  }
  if (o.ct.empty()) throw std::invalid_argument("--case DIR is required");
  if (o.boxMode != "ct" && o.boxMode != "structures") throw std::invalid_argument("--box ct|structures");
  if (o.config != "viewer" && o.config != "controlled") throw std::invalid_argument("--config viewer|controlled");
  if (!o.listBoxes) {
    if (o.tree.empty() || o.out.empty()) throw std::invalid_argument("--tree and --out are required");
    if (o.tree != "baselines") viewerTreeFromKey(o.tree);
  }
  return o;
}

struct Structure {
  std::string name, status = "ok";
  std::vector<unsigned> source; // CT sample IDs.
  double medianRaw = std::numeric_limits<double>::quiet_NaN();
  int box = -1;
  double inside = 0;
  bool ok() const { return status == "ok"; }
};
struct Pair {
  unsigned a = 0, b = 0;
  double overlapAp = 0, overlapLateral = 0;
  std::size_t shared = 0;
  int box = -1;
};

std::vector<unsigned> toBox(const std::vector<unsigned> &source, glm::ivec3 d, const VolumeBox &box) {
  const auto size = box.high - box.low;
  std::vector<unsigned> ids;
  for (auto i : source) {
    const glm::ivec3 p(int(i % unsigned(d.x)), int((i / unsigned(d.x)) % unsigned(d.y)),
                       int(i / (unsigned(d.x) * unsigned(d.y))));
    if (glm::all(glm::greaterThanEqual(p, box.low)) && glm::all(glm::lessThan(p, box.high))) {
      const auto q = p - box.low;
      ids.push_back((unsigned(q.z) * unsigned(size.y) + unsigned(q.y)) * unsigned(size.x) + unsigned(q.x));
    }
  }
  return ids;
}

double peakMb() {
  rusage usage{};
  getrusage(RUSAGE_SELF, &usage);
  return double(usage.ru_maxrss) / 1024.0;
}

struct Output {
  Table trees{"case,field,tree,config,box,x0,y0,z0,x1,y1,z1,voxels,nodes,pre_pruning_hu,build_s,peak_mb,verified,tree_cache"};
  Table structures{"case,field,tree,config,box,structure,inside,voxels,criterion,viewer_default,forms_branches,level,"
                   "blocks,trunk_fraction,block_dice,block_coverage,block_purity,subtree_dice,subtree_coverage,"
                   "subtree_purity,union3_dice,union3_blocks,ceiling_dice,ceiling_k,expand_revealed,expand_dice,"
                   "global_dice,status"};
  Table pairs{"case,field,tree,config,box,a,b,median_a,median_b,overlap_ap,overlap_lateral,ref_intersection,"
              "criterion,viewer_default,level,k,dice_a,dice_b,leak_ab,leak_ba,separated,exact,barrier_s,barrier_z,status"};
  Table navigation{"case,field,tree,box,criterion,level,k,structures,recall_block,random_block,recall_subtree,"
                   "random_subtree"};
  Table baselines{"case,field,box,structure,polarity,voxels,interval_dice,interval_low,interval_high,connected_dice,"
                  "connected_threshold,status"};
};

class Evaluation {
public:
  Evaluation(const Options &options) : o(options) {}
  int run();

private:
  Options o;
  Output out;
  MedicalVolume volume; // density = analysis field.
  std::vector<Structure> structures;
  std::vector<Pair> pairs;
  std::vector<VolumeBox> boxes;

  void load();
  void treeBox(unsigned index);
  void baselineBox(unsigned index);
  void exportMask(const std::string &name, const std::vector<unsigned> &boxIds, const VolumeBox &box) const;
  Table::Row identity(Table &table, unsigned box) const {
    auto row = table.row();
    row.set("case", o.caseId).set("field", o.fieldName).set("box", std::to_string(box));
    return row;
  }
};

void Evaluation::load() {
  auto names = o.structures.empty() ? listReferenceStructures(o.segmentations) : o.structures;
  ReferenceCaseOptions options;
  options.analysisField = o.field;
  options.assumeUnspecifiedMm = o.assumeMm;
  auto reference = loadReferenceCase(o.ct, o.segmentations, names, options);
  volume = std::move(reference.volume);
  volume.ctFile = reference.ctPath;
  const auto &raw = volume.rawDensity.empty() ? volume.density : volume.rawDensity;
  const auto d = volume.dimensions;
  const EvaluationGrid rawGrid{d, &raw};
  for (auto &r : reference.structures) {
    Structure s;
    s.name = r.name, s.source = std::move(r.sourceIds), s.status = r.status;
    if (s.ok()) {
      const auto profile = profileStructure(rawGrid, s.source);
      s.status = profile.status;
      s.medianRaw = profile.medianCore;
    }
    structures.push_back(std::move(s));
  }
  if (o.boxMode == "structures") {
    // One box that holds every evaluated structure: the masks define it, so a user without them cannot.
    std::optional<VolumeBox> hull;
    for (const auto &s : structures)
      if (s.ok())
        if (const auto b = sampleBounds(s.source, d)) hull = hull ? unionOf(*hull, *b) : *b;
    if (!hull) throw std::invalid_argument("No structure can be evaluated: there is no box to hold them");
    boxes = {*hull};
  } else boxes = analysisBoxes(raw, d, o.boxSamples);
  for (auto &s : structures)
    if (s.ok()) {
      for (unsigned b = 0; b < boxes.size(); ++b) {
        const double fraction = insideFraction(s.source, d, boxes[b]);
        if (fraction > s.inside) s.inside = fraction, s.box = int(b);
      }
      if (s.inside < minInside) s.status = "outside every box";
    }
  // Pairs are fixed on the original HU, before any tree or field is compared.
  const int ap = alignedVoxelAxis(volume.voxelToPatient, 1), lateral = alignedVoxelAxis(volume.voxelToPatient, 0);
  for (unsigned i = 0; i < structures.size(); ++i)
    for (unsigned j = i + 1; j < structures.size(); ++j) {
      const auto &a = structures[i], &b = structures[j];
      if (std::isnan(a.medianRaw) || std::isnan(b.medianRaw) || std::abs(a.medianRaw - b.medianRaw) > pairMedianHu)
        continue;
      Pair pair{i, j, projectionOverlap(d, ap, a.source, b.source), projectionOverlap(d, lateral, a.source, b.source)};
      if (std::max(pair.overlapAp, pair.overlapLateral) < pairOverlap) continue;
      std::vector<unsigned> shared;
      std::set_intersection(a.source.begin(), a.source.end(), b.source.begin(), b.source.end(),
                            std::back_inserter(shared));
      pair.shared = shared.size();
      double best = 0;
      for (unsigned c = 0; c < boxes.size(); ++c) {
        const double both = std::min(insideFraction(a.source, d, boxes[c]), insideFraction(b.source, d, boxes[c]));
        if (both >= minInside && both > best) best = both, pair.box = int(c);
      }
      pairs.push_back(pair);
    }
}

void Evaluation::exportMask(const std::string &name, const std::vector<unsigned> &boxIds, const VolumeBox &box) const {
  const ResearchSeries series{ResearchSequence::Ct, {}, volume.ctFile, volume.dimensions, volume.voxelToPatient,
                              std::vector<float>(volume.density.size())};
  const auto folder = o.out / "masks";
  fs::create_directories(folder);
  const auto path = folder / (name + ".nii.gz");
  fs::remove(path);
  writeResearchMask(series, boxToSourceIds(boxIds, box.high - box.low, box.low, volume.dimensions), path);
}

void Evaluation::treeBox(unsigned index) {
  std::vector<unsigned> members;
  for (unsigned i = 0; i < structures.size(); ++i)
    if (structures[i].ok() && structures[i].box == int(index)) members.push_back(i);
  std::vector<const Pair *> here;
  for (const auto &pair : pairs)
    if (pair.box == int(index)) here.push_back(&pair);
  if (members.empty() && here.empty()) return;
  const auto &box = boxes[index];
  const auto d = box.high - box.low;
  const auto kind = viewerTreeFromKey(o.tree);
  const auto config = o.config == "viewer" ? TreeConfig::Viewer : TreeConfig::Controlled;
  auto cropped = std::make_shared<MedicalVolume>(cropMedicalVolume(volume, box));
  const std::size_t voxels = cropped->density.size();
  std::cout << o.caseId << ' ' << o.fieldName << ' ' << o.tree << " box " << index << ": " << voxels << " voxels"
            << std::endl;
  const auto start = std::chrono::steady_clock::now();
  const auto tree = buildViewerTree(cropped, kind, config, o.treeCache, o.criteria);
  const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  const double peak = peakMb();
  std::cout << "  built " << tree.nodes << " nodes in " << num(seconds) << " s, peak " << num(peak) << " MB"
            << ", cache " << tree.cache << std::endl;
  std::cout << "  verifying the scored regions against the viewer" << std::endl;
  verifySelections(tree, verifiedBranches); // Test 0: throws when a scored region is not the viewer's.
  identity(out.trees, index).set("tree", o.tree).set("config", o.config)
      .set("x0", box.low.x).set("y0", box.low.y).set("z0", box.low.z)
      .set("x1", box.high.x).set("y1", box.high.y).set("z1", box.high.z)
      .set("voxels", std::to_string(voxels)).set("nodes", std::to_string(tree.nodes))
      .set("pre_pruning_hu", tree.prePruningHu).set("build_s", seconds).set("peak_mb", peak)
      .set("verified", "1").set("tree_cache", tree.cache).write();

  // References inside the box. Pair structures may belong to another box.
  std::map<unsigned, std::vector<unsigned>> references;
  for (auto i : members) references[i] = toBox(structures[i].source, volume.dimensions, box);
  for (const auto *pair : here)
    for (auto i : {pair->a, pair->b})
      if (!references.count(i)) references[i] = toBox(structures[i].source, volume.dimensions, box);

  // Barrier index on the field of the tree, with the connectivity of TTK trees.
  std::vector<double> barrier(here.size(), std::numeric_limits<double>::quiet_NaN());
  if ((kind == ViewerTree::Join || kind == ViewerTree::Split) && !here.empty()) {
    std::vector<unsigned> order;
    std::vector<std::vector<unsigned>> cores;
    for (const auto &[i, ids] : references) order.push_back(i), cores.push_back(erodeCore(d, ids));
    const EvaluationGrid grid{d, &tree.field};
    const auto sweep = buildMergeTree(grid, kind == ViewerTree::Split ? 1 : -1, cores, 14);
    const auto position = [&](unsigned i) {
      return std::size_t(std::find(order.begin(), order.end(), i) - order.begin());
    };
    for (std::size_t p = 0; p < here.size(); ++p) {
      const auto a = position(here[p]->a), b = position(here[p]->b);
      barrier[p] = double(std::min(sweep.coherence[a], sweep.coherence[b])) - sweep.majorityPassBetween(a, b);
    }
  }

  for (const auto &variant : tree.variants) {
    const bool shownByViewer = variant.viewerDefault || o.config == "controlled";
    for (const unsigned level : levels) {
      const auto representative = variant.representatives(level);
      const auto blocks = displayedBlocks(variant.support, representative);
      const auto count = blocks.branch.size();
      const auto subtreeSize = subtreeTotals(blocks, blocks.size);
      const std::vector<std::uint64_t> noLeak(count, 0);
      std::map<unsigned, std::vector<std::uint64_t>> overlaps;
      for (const auto &[i, ids] : references) overlaps[i] = blockOverlap(variant.support, blocks, ids);
      std::vector<std::vector<double>> blockDice, subtreeDice;
      for (auto i : members) {
        const auto &t = overlaps.at(i);
        const std::uint64_t r = references.at(i).size();
        const auto subtreeOverlap = subtreeTotals(blocks, t);
        const auto block = bestBlock(t, blocks.size, r);
        const auto subtree = bestBlock(subtreeOverlap, subtreeSize, r);
        const auto three = bestUnion(t, blocks.size, noLeak, r, 3, 0);
        auto selectable = t;
        selectable[0] = 0; // The trunk is context.
        const auto ceiling = prefixDiceCeiling(selectable, blocks.size, r);
        auto row = identity(out.structures, index);
        row.set("tree", o.tree).set("config", o.config).set("structure", structures[i].name)
            .set("inside", structures[i].inside).set("voxels", std::to_string(r)).set("criterion", variant.criterion)
            .set("viewer_default", shownByViewer ? "1" : "0").set("forms_branches", variant.formsHierarchy ? "1" : "0")
            .set("level", levelText(level)).set("blocks", std::to_string(count))
            .set("trunk_fraction", r ? double(t[0]) / double(r) : 0)
            .set("block_dice", block.score.dice).set("block_coverage", block.score.coverage)
            .set("block_purity", block.score.purity).set("subtree_dice", subtree.score.dice)
            .set("subtree_coverage", subtree.score.coverage).set("subtree_purity", subtree.score.purity)
            .set("union3_dice", three.dice).set("union3_blocks", std::to_string(three.blocks.size()))
            .set("ceiling_dice", ceiling.dice).set("ceiling_k", std::to_string(ceiling.k)).set("status", "ok");
        if (level == expansionLevel) {
          // Expand the block that holds most of the structure (chosen with the reference)
          // against raising the global limit by the same number of branches.
          const auto holder = std::size_t(std::max_element(t.begin(), t.end()) - t.begin());
          auto opened = representative;
          const auto revealed = variant.expand(opened, blocks.branch[holder], expansionChildren);
          const auto after = [&](const std::vector<unsigned> &shown) {
            const auto next = displayedBlocks(variant.support, shown);
            return bestBlock(blockOverlap(variant.support, next, references.at(i)), next.size, r).score.dice;
          };
          row.set("expand_revealed", std::to_string(revealed.size())).set("expand_dice", after(opened))
              .set("global_dice", after(variant.representatives(level + unsigned(revealed.size()))));
        }
        row.write();
        if (level == expansionLevel && shownByViewer && block.block >= 0)
          exportMask(structures[i].name, blockSamples(variant.support, representative, blocks.branch[block.block]), box);
        std::vector<double> single(count, 0), whole(count, 0);
        for (unsigned b = 1; b < count; ++b) {
          single[b] = scoreSelection(t[b], blocks.size[b], r).dice;
          whole[b] = scoreSelection(subtreeOverlap[b], subtreeSize[b], r).dice;
        }
        blockDice.push_back(std::move(single)), subtreeDice.push_back(std::move(whole));
      }
      // Suggestions without reference masks exist only in the trilinear viewer.
      if (variant.exploration && shownByViewer && level == expansionLevel && !members.empty()) {
        const auto suggested = suggestBranches(*variant.exploration, representative,
                                               TrilinearBranchCriterion::SampleSupportVolume, 20);
        std::vector<unsigned> ranking;
        for (auto b : suggested) ranking.push_back(blocks.blockOfBranch[b]);
        for (const unsigned k : {5u, 10u, 20u}) {
          const auto single = discoveryRecall(blockDice, ranking, unsigned(count), k);
          const auto whole = discoveryRecall(subtreeDice, ranking, unsigned(count), k);
          identity(out.navigation, index).set("tree", o.tree).set("criterion", variant.criterion)
              .set("level", levelText(level)).set("k", std::to_string(k)).set("structures", std::to_string(members.size()))
              .set("recall_block", single.recall).set("random_block", single.randomMean)
              .set("recall_subtree", whole.recall).set("random_subtree", whole.randomMean).write();
        }
      }
      if (level == 16) continue; // Pairs are reported from the viewer's default detail upwards.
      for (std::size_t p = 0; p < here.size(); ++p) {
        const auto &pair = *here[p];
        for (const unsigned k : {1u, 3u}) {
          const auto colors = separatePair(blocks.size, overlaps.at(pair.a), overlaps.at(pair.b),
                                           references.at(pair.a).size(), references.at(pair.b).size(), k, maxLeak,
                                           separationDice);
          identity(out.pairs, index).set("tree", o.tree).set("config", o.config)
              .set("a", structures[pair.a].name).set("b", structures[pair.b].name)
              .set("median_a", structures[pair.a].medianRaw).set("median_b", structures[pair.b].medianRaw)
              .set("overlap_ap", pair.overlapAp).set("overlap_lateral", pair.overlapLateral)
              .set("ref_intersection", std::to_string(pair.shared)).set("criterion", variant.criterion)
              .set("viewer_default", shownByViewer ? "1" : "0").set("level", levelText(level))
              .set("k", std::to_string(k)).set("dice_a", colors.a.dice).set("dice_b", colors.b.dice)
              .set("leak_ab", colors.leakAB).set("leak_ba", colors.leakBA)
              .set("separated", colors.separated ? "1" : "0").set("exact", colors.exact ? "1" : "0")
              .set("barrier_s", barrier[p]).set("barrier_z", barrier[p] / o.sigmaHat).set("status", "ok").write();
          if (level == expansionLevel && shownByViewer && k == 3) {
            const auto selected = [&](const Pick &pick) {
              std::vector<unsigned> ids;
              std::vector<char> chosen(count, 0);
              for (auto b : pick.blocks) chosen[b] = 1;
              for (unsigned v = 0; v < variant.support.branchOfSample.size(); ++v)
                if (chosen[blocks.blockOfBranch[variant.support.branchOfSample[v]]]) ids.push_back(v);
              return ids;
            };
            const auto stem = structures[pair.a].name + "__" + structures[pair.b].name;
            exportMask(stem + "-a", selected(colors.a), box);
            exportMask(stem + "-b", selected(colors.b), box);
          }
        }
      }
    }
    std::cout << "  scored " << variant.criterion << std::endl;
  }
}

// Comparators on the analysis field, both chosen with the reference (oracle).
void Evaluation::baselineBox(unsigned index) {
  const auto &box = boxes[index];
  std::vector<unsigned> members;
  for (unsigned i = 0; i < structures.size(); ++i)
    if (structures[i].ok() && structures[i].box == int(index)) members.push_back(i);
  if (members.empty()) return;
  const auto cropped = cropMedicalVolume(volume, box);
  const EvaluationGrid grid{cropped.dimensions, &cropped.density};
  std::map<int, std::vector<unsigned>> orders;
  for (auto i : members) {
    const auto ids = toBox(structures[i].source, volume.dimensions, box);
    const auto profile = profileStructure(grid, ids);
    auto row = identity(out.baselines, index);
    row.set("structure", structures[i].name).set("voxels", std::to_string(ids.size()));
    if (!profile.evaluable()) {
      row.set("status", profile.status).write();
      continue;
    }
    auto &order = orders[profile.polarity];
    if (order.empty()) order = sweepOrder(grid, profile.polarity);
    const auto connected = oracleThreshold(grid, profile.polarity, order, ids);
    const auto interval = bestHuInterval(cropped.density, ids);
    row.set("polarity", std::to_string(profile.polarity)).set("interval_dice", interval.dice)
        .set("interval_low", interval.low).set("interval_high", interval.high).set("connected_dice", connected.dice)
        .set("connected_threshold", profile.polarity * double(connected.threshold)).set("status", "ok").write();
    std::cout << "  " << structures[i].name << std::endl;
  }
}

int Evaluation::run() {
  if (o.listBoxes) {
    const auto series = loadResearchSeries(o.ct, ResearchSequence::Ct, {}, o.assumeMm);
    const auto found = analysisBoxes(series.original, series.dimensions, o.boxSamples);
    for (unsigned i = 0; i < found.size(); ++i) {
      const auto size = found[i].high - found[i].low;
      std::cout << "box " << i << ": " << found[i].low.x << ' ' << found[i].low.y << ' ' << found[i].low.z << ' '
                << found[i].high.x << ' ' << found[i].high.y << ' ' << found[i].high.z << " ("
                << std::size_t(size.x) * size.y * size.z << " voxels)\n";
    }
    return 0;
  }
  const auto start = std::chrono::steady_clock::now();
  load();
  std::cout << o.caseId << ' ' << o.fieldName << ' ' << o.tree << ": loaded " << structures.size()
            << " structures and " << boxes.size() << (boxes.size() == 1 ? " box" : " boxes") << " (--box " << o.boxMode
            << ")" << std::endl;
  fs::create_directories(o.out);
  const bool baselines = o.tree == "baselines";
  // Structures and pairs that no box holds are reported, never dropped.
  if (!baselines) {
    for (const auto &s : structures)
      if (!s.ok())
        out.structures.row().set("case", o.caseId).set("field", o.fieldName).set("tree", o.tree)
            .set("config", o.config).set("structure", s.name).set("inside", s.inside)
            .set("status", s.status).write();
    for (const auto &p : pairs)
      if (p.box < 0)
        out.pairs.row().set("case", o.caseId).set("field", o.fieldName).set("tree", o.tree).set("config", o.config)
            .set("a", structures[p.a].name).set("b", structures[p.b].name).set("status", "no box holds both").write();
  }
  for (unsigned b = 0; b < boxes.size(); ++b)
    if (baselines) baselineBox(b);
    else treeBox(b);
  if (baselines) out.baselines.save(o.out / "baselines.csv");
  else {
    out.trees.save(o.out / "trees.csv");
    out.structures.save(o.out / "structures.csv");
    out.pairs.save(o.out / "pairs.csv");
    out.navigation.save(o.out / "navigation.csv");
  }
  std::ofstream run(o.out / "run.json");
  run << "{\n  \"tool\": \"viewer_eval\",\n  \"commit\": \"" << o.commit << "\",\n  \"case\": \"" << o.caseId
      << "\",\n  \"field\": \"" << o.fieldName << "\",\n  \"analysis_field\": \""
      << (o.field ? o.field->string() : std::string()) << "\",\n  \"tree\": \"" << o.tree << "\",\n  \"config\": \""
      << o.config << "\",\n  \"criteria\": \"" << (o.criteria.empty() ? std::string("hypervolume,volume,persistence") : join(o.criteria)) << "\",\n  \"box_mode\": \""  << o.boxMode << "\",\n  \"box_samples\": " << o.boxSamples << ",\n  \"total_s\": "
      << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()
      << ",\n  \"peak_mb\": " << peakMb() << "\n}\n";
  if (!run) throw std::runtime_error("Cannot write run.json");
  return 0;
}
} // namespace

int main(int argc, char **argv) {
  try {
    return Evaluation(parse(argc, argv)).run();
  } catch (const std::exception &e) {
    std::cerr << "viewer_eval: " << e.what() << '\n';
    return 1;
  }
}
