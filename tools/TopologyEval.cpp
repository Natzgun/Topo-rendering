// topology_eval: batch answers to P1-P3 of docs/plan-implementacion.md (WP3).
// Discrete 6-connected merge trees on the analysis field, evaluated against
// reference masks that never influence the tree.
#include "topology/medical/ReferenceCase.hpp"
#include "topology/medical/ResearchSeries.hpp"
#include "topology/medical/TopologyEvaluation.hpp"
#include <sys/resource.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <thread>

using namespace topology;
namespace fs = std::filesystem;
namespace {
constexpr BranchCriterion criteria[]{BranchCriterion::Persistence, BranchCriterion::Volume,
                                     BranchCriterion::Hypervolume};
constexpr unsigned discoveryKs[]{5, 10, 20, 50};

struct Options {
  bool list = false;
  std::size_t benchmarkVoxels = 0; // Test 10: synthetic memory/time budget check.
  double budgetMb = 0;
  fs::path ct, segmentations, out;
  std::optional<fs::path> field;
  bool assumeMm = false;
  std::vector<std::string> structures;
  std::string caseId, fieldName = "raw", commit = "unknown";
  double sigmaHat = std::numeric_limits<double>::quiet_NaN();
  std::vector<unsigned> levels{8, 16, 32, 64, 128, 256, 512, 1024};
  unsigned practical = 64, threads = 4;
  double pairMedianHu = 30, pairOverlap = .1;
  // Qualitative figures: masks of the ceiling, best subtree and oracle component.
  std::vector<std::string> exportMasks;
  std::string exportCriterion = "volume";
  unsigned exportLevel = 64;
};

std::vector<std::string> split(const std::string &text, char separator) {
  std::vector<std::string> parts;
  std::stringstream stream(text);
  for (std::string part; std::getline(stream, part, separator);)
    if (!part.empty()) parts.push_back(part);
  return parts;
}
std::string num(double value) {
  if (std::isnan(value)) return "nan";
  if (std::isinf(value)) return value > 0 ? "inf" : "-inf";
  char buffer[64];
  std::snprintf(buffer, sizeof buffer, "%.10g", value);
  return buffer;
}
std::string cell(const std::string &text) {
  if (text.find_first_of(",\"\n") == std::string::npos) return text;
  std::string quoted = "\"";
  for (char c : text) quoted += c == '"' ? std::string("\"\"") : std::string(1, c);
  return quoted + "\"";
}
// One CSV row addressed by column name; unset columns stay empty.
struct CsvRow {
  const std::vector<std::string> &columns;
  std::vector<std::string> values;
  explicit CsvRow(const std::vector<std::string> &c) : columns(c), values(c.size()) {}
  CsvRow &set(const std::string &column, const std::string &value) {
    const auto it = std::find(columns.begin(), columns.end(), column);
    if (it == columns.end()) throw std::logic_error("Unknown CSV column " + column);
    values[std::size_t(it - columns.begin())] = cell(value);
    return *this;
  }
  std::string text() const {
    std::string line;
    for (std::size_t i = 0; i < values.size(); ++i) line += (i ? "," : "") + values[i];
    return line + '\n';
  }
};
std::string header(const std::vector<std::string> &columns) {
  std::string line;
  for (std::size_t i = 0; i < columns.size(); ++i) line += (i ? "," : "") + columns[i];
  return line + '\n';
}
const std::vector<std::string> structureColumns{
    "case", "field", "structure", "polarity", "criterion", "M", "tau", "blocks", "voxels", "core_voxels",
    "median_core", "median_shell", "ceiling", "k_star", "best_subtree", "oracle_dice", "oracle_threshold", "status"};
const std::vector<std::string> pairColumns{
    "case", "field", "a", "b", "polarity_a", "polarity_b", "median_a", "median_b", "coherence_a", "coherence_b",
    "pass", "s", "sigma_hat", "z", "level", "pass_first", "s_first", "s_q25", "z_first", "overlap_ap", "overlap_lateral", "front", "candidate", "criterion", "M", "ceiling_a",
    "ceiling_b", "leak_ab", "leak_ba", "status"};

std::string json(const std::string &text) {
  std::string escaped = "\"";
  for (char c : text) {
    if (c == '"' || c == '\\') escaped += '\\';
    if (static_cast<unsigned char>(c) < 0x20) {
      char buffer[8];
      std::snprintf(buffer, sizeof buffer, "\\u%04x", c);
      escaped += buffer;
    } else escaped += c;
  }
  return escaped + "\"";
}
std::string polarityText(int polarity) { return polarity > 0 ? "+1" : "-1"; }

Options parse(int argc, char **argv) {
  Options o;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    const auto value = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("Missing value for " + a);
      return argv[++i];
    };
    if (a == "--list") o.list = true;
    else if (a == "--benchmark-voxels") o.benchmarkVoxels = std::stoull(value());
    else if (a == "--budget-mb") o.budgetMb = std::stod(value());
    else if (a == "--case") {
      const fs::path dir = value();
      o.ct = dir / "ct.nii.gz", o.segmentations = dir / "segmentations";
      if (o.caseId.empty()) o.caseId = dir.filename().string();
      o.assumeMm = true; // TotalSegmentator v2 headers leave xyzt_units unset.
    } else if (a == "--ct") o.ct = value();
    else if (a == "--segmentations") o.segmentations = value();
    else if (a == "--assume-mm") o.assumeMm = true;
    else if (a == "--analysis-field") o.field = fs::path(value());
    else if (a == "--structures") o.structures = split(value(), ',');
    else if (a == "--case-id") o.caseId = value();
    else if (a == "--field-name") o.fieldName = value();
    else if (a == "--commit") o.commit = value();
    else if (a == "--sigma-hat") o.sigmaHat = std::stod(value());
    else if (a == "--out") o.out = value();
    else if (a == "--threads") o.threads = unsigned(std::max(1, std::stoi(value())));
    else if (a == "--practical-level") o.practical = unsigned(std::stoul(value()));
    else if (a == "--export-masks") o.exportMasks = split(value(), ',');
    else if (a == "--export-criterion") o.exportCriterion = value();
    else if (a == "--export-level") o.exportLevel = unsigned(std::stoul(value()));
    else if (a == "--levels") {
      o.levels.clear();
      for (const auto &level : split(value(), ',')) o.levels.push_back(unsigned(std::stoul(level)));
    } else if (a == "--help") {
      std::cout << "topology_eval (--case DIR | --ct CT --segmentations DIR [--assume-mm])\n"
                   "  --list                         Structure voxels, core medians and polarity\n"
                   "  --structures a,b,...           Reference masks to evaluate (default: all)\n"
                   "  --analysis-field FIELD.nii.gz  Replaces the CT values (same grid)\n"
                   "  --case-id ID --field-name NAME --sigma-hat HU --commit SHA\n"
                   "  --levels 8,16,...  --practical-level 64  --threads N  --out DIR\n"
                   "  --benchmark-voxels N [--budget-mb B]  Synthetic run; fails above B MB peak\n"
                   "  --export-masks a,b --export-criterion volume --export-level 64\n"
                   "                                 Write <out>/masks/<s>-{ceiling,subtree,oracle}.nii.gz\n";
      std::exit(0);
    } else throw std::invalid_argument("Unknown option: " + a);
  }
  if (o.benchmarkVoxels) return o;
  if (o.ct.empty() || o.segmentations.empty()) throw std::invalid_argument("Use --case DIR or --ct and --segmentations");
  if (!o.list && o.out.empty()) throw std::invalid_argument("--out DIR is required unless --list");
  if (o.caseId.empty()) o.caseId = o.ct.parent_path().filename().string();
  return o;
}

struct Geometry {
  double meanAnterior = 0; // Mean patient y (RAS: larger is anterior).
};

void writeFile(const fs::path &path, const std::string &text) {
  std::ofstream output(path, std::ios::binary);
  output << text;
  if (!output) throw std::runtime_error("Cannot write " + path.string());
}

// Smooth multi-scale field plus noise on a cube of about N samples: the tree,
// three hierarchies and all levels, as in one polarity of a real case.
int benchmark(const Options &o) {
  using Clock = std::chrono::steady_clock;
  const auto start = Clock::now();
  const int side = std::max(4, int(std::cbrt(double(o.benchmarkVoxels))));
  const glm::ivec3 d(side, side, int((o.benchmarkVoxels + std::size_t(side) * side - 1) / (std::size_t(side) * side)));
  std::vector<float> field(std::size_t(d.x) * d.y * d.z);
  std::uint32_t state = 12345;
  for (std::size_t i = 0; i < field.size(); ++i) {
    const float x = float(i % d.x), y = float((i / d.x) % d.y), z = float(i / (std::size_t(d.x) * d.y));
    state = state * 1664525u + 1013904223u;
    field[i] = 100 * std::sin(x * .05f) * std::cos(y * .07f) + 40 * std::sin(z * .11f + x * .02f) +
               float(state >> 8) / float(1 << 24) * 20 - 10;
  }
  const EvaluationGrid grid{d, &field};
  const auto tree = buildMergeTree(grid, 1);
  std::size_t blocks = 0;
  for (auto criterion : criteria) {
    const auto hierarchy = branchHierarchy(tree, criterion);
    for (auto M : o.levels) blocks += blocksAtLevel(tree, hierarchy, M).keptBranches.size();
  }
  rusage usage{};
  getrusage(RUSAGE_SELF, &usage);
  const double peak = double(usage.ru_maxrss) / 1024.0;
  std::cout << "benchmark " << o.benchmarkVoxels << " voxels requested, " << field.size() << " used (" << d.x << 'x' << d.y << 'x' << d.z << "): "
            << tree.maxima << " maxima, " << blocks << " blocks over all levels, "
            << num(std::chrono::duration<double>(Clock::now() - start).count()) << " s, peak " << num(peak)
            << " MB\n";
  if (o.budgetMb > 0 && peak > o.budgetMb)
    throw std::runtime_error("peak " + num(peak) + " MB exceeds the budget of " + num(o.budgetMb) + " MB");
  return 0;
}

int list(const Options &o) {
  auto names = o.structures.empty() ? listReferenceStructures(o.segmentations) : o.structures;
  ReferenceCaseOptions options;
  options.analysisField = o.field;
  options.assumeUnspecifiedMm = o.assumeMm;
  const auto reference = loadReferenceCase(o.ct, o.segmentations, names, options);
  const EvaluationGrid grid{reference.volume.dimensions, &reference.volume.density};
  const auto d = reference.volume.dimensions;
  std::cout << "case " << o.caseId << "  grid " << d.x << 'x' << d.y << 'x' << d.z << "  field "
            << (reference.fieldPath.empty() ? "raw CT" : reference.fieldPath)
            << (reference.unitsAssumedMm ? "  (units assumed mm)" : "") << '\n';
  std::cout << "structure voxels core median_core median_shell polarity\n";
  for (const auto &s : reference.structures) {
    if (!s.evaluable()) {
      std::cout << s.name << ' ' << s.sourceIds.size() << " - - - " << s.status << '\n';
      continue;
    }
    const auto p = profileStructure(grid, s.sourceIds);
    std::cout << s.name << ' ' << p.voxels << ' ' << p.coreVoxels << ' ' << num(p.medianCore) << ' '
              << num(p.medianShell) << ' ' << (p.evaluable() ? polarityText(p.polarity) : p.status) << '\n';
  }
  for (const auto &overlap : reference.overlaps)
    std::cout << "overlap " << overlap.a << ' ' << overlap.b << ' ' << overlap.voxels << '\n';
  return 0;
}

int evaluate(const Options &o) {
  using Clock = std::chrono::steady_clock;
  const auto started = Clock::now();
  const auto seconds = [](Clock::time_point since) { return std::chrono::duration<double>(Clock::now() - since).count(); };
  auto names = o.structures.empty() ? listReferenceStructures(o.segmentations) : o.structures;
  ReferenceCaseOptions options;
  options.analysisField = o.field;
  options.assumeUnspecifiedMm = o.assumeMm;
  const auto loadStart = Clock::now();
  const auto reference = loadReferenceCase(o.ct, o.segmentations, names, options);
  const double loadSeconds = seconds(loadStart);
  const EvaluationGrid grid{reference.volume.dimensions, &reference.volume.density};
  const auto &affine = reference.volume.voxelToPatient;
  const auto S = reference.structures.size();

  // Profiles, statuses and geometry.
  std::vector<StructureProfile> profiles(S);
  std::vector<std::string> status(S);
  std::vector<Geometry> geometry(S);
  for (std::size_t i = 0; i < S; ++i) {
    const auto &s = reference.structures[i];
    status[i] = s.status;
    if (!s.evaluable()) continue;
    profiles[i] = profileStructure(grid, s.sourceIds);
    status[i] = profiles[i].status;
    double y = 0;
    const auto d = grid.dimensions;
    for (auto v : s.sourceIds) {
      const glm::vec4 p(float(v % unsigned(d.x)), float((v / unsigned(d.x)) % unsigned(d.y)),
                        float(v / (unsigned(d.x) * unsigned(d.y))), 1);
      y += (affine * p).y;
    }
    geometry[i].meanAnterior = y / double(s.sourceIds.size());
  }
  const auto ok = [&](std::size_t i) { return status[i] == "ok"; };
  const int apAxis = alignedVoxelAxis(affine, 1), lateralAxis = alignedVoxelAxis(affine, 0);

  std::vector<unsigned> levels = o.levels;
  std::sort(levels.begin(), levels.end());
  levels.erase(std::unique(levels.begin(), levels.end()), levels.end());
  std::vector<unsigned> computed = levels;
  for (auto extra : {o.practical, o.exportLevel})
    if (!std::binary_search(computed.begin(), computed.end(), extra)) {
      computed.push_back(extra);
      std::sort(computed.begin(), computed.end());
    }
  if (!o.exportMasks.empty() && o.exportCriterion != "persistence" && o.exportCriterion != "volume" &&
      o.exportCriterion != "hypervolume")
    throw std::invalid_argument("--export-criterion must be persistence, volume or hypervolume");
  std::optional<ResearchSeries> maskSeries;
  std::vector<std::string> maskRecords;
  const auto writeMask = [&](const std::string &structure, const char *kind, const std::vector<unsigned> &ids,
                             double dice, int polarity) {
    if (!maskSeries)
      maskSeries = ResearchSeries{ResearchSequence::Ct, {}, reference.ctPath, grid.dimensions, affine,
                                  std::vector<float>(grid.size())};
    const auto folder = o.out / "masks";
    fs::create_directories(folder);
    const auto path = folder / (structure + "-" + kind + ".nii.gz");
    fs::remove(path);
    writeResearchMask(*maskSeries, ids, path);
    maskRecords.push_back("{\"structure\": " + json(structure) + ", \"kind\": " + json(kind) +
                          ", \"file\": " + json(path.filename().string()) + ", \"voxels\": " +
                          std::to_string(ids.size()) + ", \"dice\": " + num(dice) + ", \"polarity\": " +
                          std::to_string(polarity) + "}");
  };

  // Per-structure, per-pair results filled in by the polarity sweeps.
  std::map<std::tuple<std::size_t, int, unsigned>, std::string> structureRows; // (structure, criterion, M)
  struct PairCriterion { double ceilingA = NAN, ceilingB = NAN, leakAB = NAN, leakBA = NAN; };
  struct PairResult {
    double pass = NAN, level = NAN, levelQ25 = NAN; // First contact and the plan's median level.
    double majorityPass = NAN, coherenceA = NAN, coherenceB = NAN; // Bulk separability.
    std::array<PairCriterion, 3> byCriterion;
  };
  std::map<std::pair<std::size_t, std::size_t>, PairResult> pairResults;
  std::vector<std::string> discoveryRows, fieldRows;
  std::vector<OracleThreshold> oracles(S);
  double sweepSeconds = 0, oracleSeconds = 0;

  const std::string identity = cell(o.caseId) + ',' + cell(o.fieldName); // discovery and fields rows
  for (int polarity : {1, -1}) {
    std::vector<std::size_t> members;
    for (std::size_t i = 0; i < S; ++i)
      if (ok(i) && profiles[i].polarity == polarity) members.push_back(i);
    if (members.size() > maxPassStructures) throw std::runtime_error("More than 128 structures share a polarity");
    std::vector<std::vector<unsigned>> cores;
    for (auto i : members) cores.push_back(erodeCore(grid.dimensions, reference.structures[i].sourceIds));
    const auto sweepStart = Clock::now();
    const auto tree = buildMergeTree(grid, polarity, cores);
    const double treeSeconds = seconds(sweepStart);
    sweepSeconds += treeSeconds;
    fieldRows.push_back(identity + ',' + polarityText(polarity) + ',' + std::to_string(grid.size()) + ',' +
                        std::to_string(tree.maxima) + ',' + std::to_string(tree.saddles) + ',' +
                        std::to_string(members.size()));

    // Oracle connected thresholds, one union-find sweep per structure.
    const auto oracleStart = Clock::now();
    std::atomic<std::size_t> next{0};
    std::vector<std::thread> workers;
    std::vector<std::string> errors(o.threads);
    for (unsigned t = 0; t < std::min<std::size_t>(o.threads, members.size()); ++t)
      workers.emplace_back([&, t] {
        try {
          for (std::size_t m; (m = next++) < members.size();)
            oracles[members[m]] = oracleThreshold(grid, polarity, tree.order, reference.structures[members[m]].sourceIds);
        } catch (const std::exception &e) { errors[t] = e.what(); }
      });
    for (auto &worker : workers) worker.join();
    for (const auto &error : errors)
      if (!error.empty()) throw std::runtime_error(error);
    oracleSeconds += seconds(oracleStart);

    for (int c = 0; c < 3; ++c) {
      const auto criterion = criteria[c];
      const auto hierarchy = branchHierarchy(tree, criterion);
      for (auto M : computed) {
        const auto level = blocksAtLevel(tree, hierarchy, M);
        const bool reported = std::binary_search(levels.begin(), levels.end(), M);
        std::vector<StructureAtLevel> results;
        for (auto i : members) {
          results.push_back(evaluateStructure(tree, hierarchy, level, reference.structures[i].sourceIds));
          const auto &r = results.back();
          if (!reported) continue;
          const auto &p = profiles[i];
          const auto &oracle = oracles[i];
          structureRows[{i, c, M}] = CsvRow(structureColumns)
              .set("case", o.caseId).set("field", o.fieldName).set("structure", reference.structures[i].name)
              .set("polarity", polarityText(polarity)).set("criterion", branchCriterionName(criterion))
              .set("M", std::to_string(M)).set("tau", num(level.tau))
              .set("blocks", std::to_string(level.keptBranches.size())).set("voxels", std::to_string(p.voxels))
              .set("core_voxels", std::to_string(p.coreVoxels)).set("median_core", num(p.medianCore))
              .set("median_shell", num(p.medianShell)).set("ceiling", num(r.ceiling.dice))
              .set("k_star", std::to_string(r.ceiling.k)).set("best_subtree", num(r.bestSubtree))
              .set("oracle_dice", num(oracle.dice)).set("oracle_threshold", num(polarity * double(oracle.threshold)))
              .set("status", "ok").text();
        }
        if (M == o.exportLevel && o.exportCriterion == branchCriterionName(criterion))
          for (std::size_t x = 0; x < members.size(); ++x) {
            const auto &name = reference.structures[members[x]].name;
            if (std::find(o.exportMasks.begin(), o.exportMasks.end(), name) == o.exportMasks.end()) continue;
            const auto &r = results[x];
            writeMask(name, "ceiling", samplesInBlocks(tree, hierarchy, level, r.ceiling.chosen), r.ceiling.dice, polarity);
            writeMask(name, "subtree", samplesInSubtree(tree, hierarchy, level, r.bestSubtreeBlock), r.bestSubtree, polarity);
            const auto &oracle = oracles[members[x]];
            writeMask(name, "oracle", thresholdComponent(grid, polarity, oracle.seed, oracle.threshold), oracle.dice,
                      polarity);
          }
        if (M != o.practical) continue;
        // Pairs: ceilings and leaks of one ceiling mask into the other structure.
        for (std::size_t x = 0; x < members.size(); ++x)
          for (std::size_t y = x + 1; y < members.size(); ++y) {
            auto &pc = pairResults[{members[x], members[y]}].byCriterion[c];
            pc.ceilingA = results[x].ceiling.dice, pc.ceilingB = results[y].ceiling.dice;
            pc.leakAB = ceilingLeak(tree, hierarchy, level, results[x].ceiling.chosen, reference.structures[members[y]].sourceIds);
            pc.leakBA = ceilingLeak(tree, hierarchy, level, results[y].ceiling.chosen, reference.structures[members[x]].sourceIds);
          }
        // Discovery without seeds: rank the visible non-root branches.
        std::vector<std::vector<double>> subtreeDice;
        for (const auto &r : results) subtreeDice.push_back(r.subtreeDice);
        const auto sizes = subtreeSizes(level);
        for (const char *ranking : {"volume", "persistence"}) {
          std::vector<unsigned> order;
          for (unsigned b = 1; b < level.keptBranches.size(); ++b) order.push_back(b);
          std::stable_sort(order.begin(), order.end(), [&](unsigned x, unsigned y) {
            if (std::string(ranking) == "volume") return sizes[x] > sizes[y];
            return hierarchy.branches[level.keptBranches[x]].persistence() >
                   hierarchy.branches[level.keptBranches[y]].persistence();
          });
          for (auto k : discoveryKs) {
            const auto d = discoveryRecall(subtreeDice, order, unsigned(level.keptBranches.size()), k);
            discoveryRows.push_back(identity + ',' + polarityText(polarity) + ',' + branchCriterionName(criterion) +
                                    ',' + std::to_string(M) + ',' + ranking + ',' + std::to_string(k) + ',' +
                                    std::to_string(members.size()) + ',' + num(d.recall) + ',' + num(d.randomMean) +
                                    ',' + num(d.randomStd));
          }
        }
      }
    }
    // Separability: pass values from the same sweep.
    for (std::size_t x = 0; x < members.size(); ++x)
      for (std::size_t y = x + 1; y < members.size(); ++y) {
        auto &pr = pairResults[{members[x], members[y]}];
        pr.pass = tree.passBetween(x, y);
        pr.majorityPass = tree.majorityPassBetween(x, y);
        pr.coherenceA = tree.coherence[x], pr.coherenceB = tree.coherence[y];
        pr.level = std::min(orientedQuantile(grid, polarity, cores[x], .5), orientedQuantile(grid, polarity, cores[y], .5));
        pr.levelQ25 = std::min(orientedQuantile(grid, polarity, cores[x], .25), orientedQuantile(grid, polarity, cores[y], .25));
      }
  }

  // ---- write
  fs::create_directories(o.out);
  std::string structures = header(structureColumns);
  for (std::size_t i = 0; i < S; ++i) {
    if (!ok(i)) {
      structures += CsvRow(structureColumns).set("case", o.caseId).set("field", o.fieldName)
          .set("structure", reference.structures[i].name)
          .set("voxels", std::to_string(reference.structures[i].sourceIds.size())).set("status", status[i]).text();
      continue;
    }
    for (int c = 0; c < 3; ++c)
      for (auto M : levels) structures += structureRows.at({i, c, M});
  }
  std::string pairs = header(pairColumns);
  for (std::size_t i = 0; i < S; ++i)
    for (std::size_t j = i + 1; j < S; ++j) {
      const auto &a = reference.structures[i], &b = reference.structures[j];
      CsvRow row(pairColumns);
      row.set("case", o.caseId).set("field", o.fieldName).set("a", a.name).set("b", b.name);
      if (!ok(i) || !ok(j)) {
        pairs += row.set("status", !ok(i) ? status[i] + " (" + a.name + ")" : status[j] + " (" + b.name + ")").text();
        continue;
      }
      const auto &pi = profiles[i], &pj = profiles[j];
      const double ap = projectionOverlap(grid.dimensions, apAxis, a.sourceIds, b.sourceIds);
      const double lateral = projectionOverlap(grid.dimensions, lateralAxis, a.sourceIds, b.sourceIds);
      const bool samePolarity = pi.polarity == pj.polarity;
      const bool candidate = samePolarity && std::abs(pi.medianCore - pj.medianCore) <= o.pairMedianHu &&
                             std::max(ap, lateral) >= o.pairOverlap;
      row.set("polarity_a", polarityText(pi.polarity)).set("polarity_b", polarityText(pj.polarity))
          .set("median_a", num(pi.medianCore)).set("median_b", num(pj.medianCore)).set("sigma_hat", num(o.sigmaHat))
          .set("overlap_ap", num(ap)).set("overlap_lateral", num(lateral))
          .set("front", geometry[i].meanAnterior >= geometry[j].meanAnterior ? a.name : b.name)
          .set("candidate", candidate ? "1" : "0");
      if (!samePolarity) {
        pairs += row.set("status", "different polarity").text();
        continue;
      }
      const auto &pr = pairResults.at({i, j});
      // Primary: bulk separability (>= 0; 0 = no barrier). Secondary: the plan's first-contact definition.
      const double s = std::min(pr.coherenceA, pr.coherenceB) - pr.majorityPass, sFirst = pr.level - pr.pass;
      row.set("coherence_a", num(pr.coherenceA)).set("coherence_b", num(pr.coherenceB))
          .set("pass", num(pr.majorityPass)).set("s", num(s)).set("z", num(s / o.sigmaHat))
          .set("level", num(pr.level)).set("pass_first", num(pr.pass)).set("s_first", num(sFirst))
          .set("s_q25", num(pr.levelQ25 - pr.pass)).set("z_first", num(sFirst / o.sigmaHat))
          .set("M", std::to_string(o.practical));
      for (int c = 0; c < 3; ++c) {
        const auto &pc = pr.byCriterion[c];
        pairs += row.set("criterion", branchCriterionName(criteria[c])).set("ceiling_a", num(pc.ceilingA))
                     .set("ceiling_b", num(pc.ceilingB)).set("leak_ab", num(pc.leakAB)).set("leak_ba", num(pc.leakBA))
                     .set("status", "ok").text();
      }
    }
  std::string discovery = "case,field,polarity,criterion,M,ranking,k,structures,recall,random_mean,random_std\n";
  for (const auto &row : discoveryRows) discovery += row + '\n';
  // Timings are not reproducible; they live in run.json only.
  std::string fields = "case,field,polarity,voxels,maxima,saddles,structures\n";
  for (const auto &row : fieldRows) fields += row + '\n';
  writeFile(o.out / "structures.csv", structures);
  writeFile(o.out / "pairs.csv", pairs);
  writeFile(o.out / "discovery.csv", discovery);
  writeFile(o.out / "fields.csv", fields);

  rusage usage{};
  getrusage(RUSAGE_SELF, &usage);
  std::ostringstream run;
  const auto d = grid.dimensions;
  run << "{\n  \"tool\": \"topology_eval\",\n  \"commit\": " << json(o.commit) << ",\n  \"case\": " << json(o.caseId)
      << ",\n  \"field\": " << json(o.fieldName) << ",\n  \"ct\": " << json(reference.ctPath)
      << ",\n  \"ct_sha256\": " << json(reference.ctSha256) << ",\n  \"analysis_field\": " << json(reference.fieldPath)
      << ",\n  \"analysis_field_sha256\": " << json(reference.fieldSha256)
      << ",\n  \"units_assumed_mm\": " << (reference.unitsAssumedMm ? "true" : "false")
      << ",\n  \"grid\": [" << d.x << ", " << d.y << ", " << d.z << "]"
      << ",\n  \"sigma_hat\": " << (std::isnan(o.sigmaHat) ? "null" : num(o.sigmaHat))
      << ",\n  \"connectivity\": 6,\n  \"levels\": [";
  for (std::size_t i = 0; i < levels.size(); ++i) run << (i ? ", " : "") << levels[i];
  run << "],\n  \"practical_level\": " << o.practical << ",\n  \"threads\": " << o.threads
      << ",\n  \"pair_median_hu\": " << num(o.pairMedianHu) << ",\n  \"pair_overlap\": " << num(o.pairOverlap)
      << ",\n  \"overlaps\": [";
  for (std::size_t i = 0; i < reference.overlaps.size(); ++i)
    run << (i ? ", " : "") << "{\"a\": " << json(reference.overlaps[i].a) << ", \"b\": " << json(reference.overlaps[i].b)
        << ", \"voxels\": " << reference.overlaps[i].voxels << "}";
  run << "],\n  \"seconds\": {\"load\": " << num(loadSeconds) << ", \"trees\": " << num(sweepSeconds)
      << ", \"oracles\": " << num(oracleSeconds) << ", \"total\": " << num(seconds(started)) << "},\n"
      << "  \"peak_rss_mb\": " << num(double(usage.ru_maxrss) / 1024.0) << "\n}\n";
  writeFile(o.out / "run.json", run.str());
  if (!maskRecords.empty()) {
    std::string masks = "{\n  \"case\": " + json(o.caseId) + ",\n  \"field\": " + json(o.fieldName) +
                        ",\n  \"criterion\": " + json(o.exportCriterion) + ",\n  \"M\": " +
                        std::to_string(o.exportLevel) + ",\n  \"masks\": [\n    ";
    for (std::size_t i = 0; i < maskRecords.size(); ++i) masks += (i ? ",\n    " : "") + maskRecords[i];
    writeFile(o.out / "masks" / "masks.json", masks + "\n  ]\n}\n");
  }
  std::cout << "topology_eval " << o.caseId << " / " << o.fieldName << ": " << S << " structures in "
            << num(seconds(started)) << " s, peak " << num(double(usage.ru_maxrss) / 1024.0) << " MB\n";
  return 0;
}
} // namespace

int main(int argc, char **argv) {
  try {
    const auto options = parse(argc, argv);
    if (options.benchmarkVoxels) return benchmark(options);
    return options.list ? list(options) : evaluate(options);
  } catch (const std::exception &e) {
    std::cerr << "topology_eval: " << e.what() << '\n';
    return 1;
  }
}
