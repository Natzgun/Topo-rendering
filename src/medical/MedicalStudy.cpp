#include "topology/medical/MedicalStudy.hpp"
#include <openssl/evp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <unistd.h>

namespace topology {
namespace {
void require(bool condition, const char *message) {
  if (!condition) throw std::invalid_argument(message);
}
std::size_t gridSize(glm::ivec3 dims) {
  std::size_t size = 1;
  for (int a = 0; a < 3; ++a) {
    require(dims[a] > 0 && std::size_t(dims[a]) <= std::numeric_limits<unsigned>::max()/size,
            "Invalid study grid dimensions");
    size *= dims[a];
  }
  return size;
}
bool inside(glm::ivec3 p, glm::ivec3 dims) {
  return glm::all(glm::greaterThanEqual(p, glm::ivec3(0))) && glm::all(glm::lessThan(p, dims));
}
glm::ivec3 coordinates(unsigned id, glm::ivec3 dims) {
  return {int(id % unsigned(dims.x)), int((id / unsigned(dims.x)) % unsigned(dims.y)),
          int(std::size_t(id)/(std::size_t(dims.x)*dims.y))};
}
unsigned index(glm::ivec3 p, glm::ivec3 dims) {
  return unsigned((std::size_t(p.z)*dims.y + p.y)*dims.x + p.x);
}
template<class Visit> void neighbors(unsigned id, glm::ivec3 dims, Visit visit) {
  const auto p = coordinates(id, dims);
  for (int a = 0; a < 3; ++a) for (int sign : {-1, 1}) {
    auto q = p; q[a] += sign;
    if (inside(q, dims)) visit(index(q, dims));
  }
}
void validate(const OrganVolume &v) {
  const auto size = gridSize(v.dimensions);
  require(v.density.size() == size && v.mask.size() == size, "Study volume size mismatch");
}
std::string utcNow() {
  const auto now = std::time(nullptr);
  std::tm utc{};
  gmtime_r(&now, &utc);
  std::ostringstream out; out << std::put_time(&utc, "%Y-%m-%dT%H:%M:%SZ");
  return out.str();
}
std::string jsonString(const std::string &text) {
  std::ostringstream out; out << '"';
  for (unsigned char c : text) {
    if (c == '"' || c == '\\') out << '\\' << char(c);
    else if (c < 32) out << "\\u" << std::hex << std::setw(4) << std::setfill('0') << unsigned(c) << std::dec;
    else out << char(c);
  }
  out << '"'; return out.str();
}
template<class T> std::string number(T value) {
  std::ostringstream out; out << std::setprecision(17) << value; return out.str();
}
std::string csvString(std::string text) {
  std::string result = "\"";
  for (char c : text) { if (c == '"') result += '"'; result += c; }
  return result + '"';
}
struct Field { std::string name, csv, json; };
std::vector<Field> fields(const StudyRecord &r) {
  std::vector<Field> f;
  const auto text = [&](const char *key, const std::string &value) {
    auto csv = value;
    // Quoting alone does not prevent spreadsheet formula execution.
    if (!csv.empty() && std::string("=+-@\t\r\n").find(csv.front()) != std::string::npos) csv.insert(csv.begin(), '\'');
    f.push_back({key, csv, jsonString(value)});
  };
  const auto numeric = [&](const char *key, auto value) {
    const auto s = number(value); f.push_back({key, s, s});
  };
  const auto real = [&](const char *key, double value) {
    require(std::isfinite(value), "Cannot export nonfinite study value");
    numeric(key, value);
  };
  const auto optional = [&](const char *key, std::optional<double> value) {
    if (value) real(key, *value); else f.push_back({key, "", "null"});
  };
  const auto boolean = [&](const char *key, bool value) {
    f.push_back({key, value ? "true" : "false", value ? "true" : "false"});
  };
  const auto position = [&](const char *key, glm::ivec3 value) {
    const auto x = number(value.x), y = number(value.y), z = number(value.z);
    f.push_back({key, x + " " + y + " " + z, "[" + x + "," + y + "," + z + "]"});
  };
  text("captured_utc", r.capturedAt); text("trial", r.protocol.trial);
  text("dataset", r.datasetDirectory); numeric("case", r.caseNumber);
  text("ct_file", r.ctFile); text("labels_file", r.labelsFile); text("source_sha256", r.sourceFingerprint);
  position("source_dimensions", r.sourceDimensions); position("crop_offset", r.cropOffset);
  position("crop_dimensions", r.cropDimensions); position("seed_original", r.protocol.seed);
  position("reference_seed_original", r.referenceSeed);
  numeric("reference_label", r.referenceLabel); numeric("reference_anchor", r.referenceAnchor);
  text("method", r.protocol.method); text("algorithm", r.protocol.algorithm);
  text("interpolant", r.protocol.interpolant); numeric("field", r.protocol.field);
  text("roi_mode", r.protocol.roiMode); boolean("label_assisted_roi", r.protocol.labelAssistedRoi);
  boolean("guide_visible", r.protocol.guideVisible);
  boolean("reference_used_for_tuning", r.protocol.usedReferenceForTuning);
  real("hu_low", r.protocol.huLow); real("hu_high", r.protocol.huHigh);
  optional("radius_mm", r.protocol.radiusMm);
  numeric("intervals", r.protocol.intervals); real("overlap", r.protocol.overlap);
  numeric("detail_criterion", r.protocol.detailCriterion); real("detail_threshold", r.protocol.detailThreshold);
  numeric("selection_edits", r.protocol.selectionEdits); optional("elapsed_seconds", r.protocol.elapsedSeconds);
  real("window_center", r.protocol.windowCenter); real("window_width", r.protocol.windowWidth);
  real("opacity", r.protocol.opacity); real("context_opacity", r.protocol.contextOpacity);
  real("camera_yaw", r.protocol.yaw); real("camera_pitch", r.protocol.pitch); real("camera_distance", r.protocol.distance);
  real("step_voxels", r.protocol.stepVoxels);
  const auto &m = r.metrics;
  numeric("selected_samples", m.selected); numeric("intersection_samples", m.intersection);
  numeric("outside_samples", m.outside()); numeric("reference_samples_full", m.reference);
  numeric("reference_samples_in_domain", m.referenceInDomain);
  real("coverage_full", m.coverage); real("coverage_in_domain", m.coverageInDomain);
  real("purity", m.purity.value_or(0)); // Replaced below with null for an empty selection.
  if (!m.purity) f.back() = {"purity", "", "null"};
  real("dice_full", m.dice); real("lesion_fraction_in_domain", m.domainFraction);
  real("voxel_mm3", m.voxelMm3); real("outside_mm3_estimate", m.outside()*m.voxelMm3);
  numeric("selection_run_count", r.selectionRuns.size());
  text("notes", r.protocol.notes);
  return f;
}
} // namespace

std::vector<uint8_t> selectHuInterval(const OrganVolume &v, float low, float high,
                                     std::optional<glm::ivec3> seed, float radiusMm) {
  validate(v);
  require(std::isfinite(low) && std::isfinite(high) && low <= high, "Expected finite HU low <= high");
  require(std::isfinite(radiusMm) && radiusMm >= 0 && (seed || radiusMm == 0),
          "Expected a nonnegative HU selection radius with a seed");
  const auto allowed = [&](unsigned i) {
    require(std::isfinite(v.density[i]), "Nonfinite HU sample");
    return v.mask[i] && v.density[i] >= low && v.density[i] <= high;
  };
  std::vector<uint8_t> selected(v.density.size(), 0);
  if (!seed) {
    for (unsigned i = 0; i < selected.size(); ++i) selected[i] = allowed(i);
    return selected;
  }
  require(inside(*seed, v.dimensions), "Connected HU seed outside analysis box");
  const auto first = index(*seed, v.dimensions);
  if (!allowed(first)) return selected;
  const glm::mat3 toPatient(v.voxelToPatient);
  const float radiusSquared = radiusMm * radiusMm;
  std::vector<unsigned> queue{first}; selected[first] = 1;
  for (std::size_t head = 0; head < queue.size(); ++head)
    neighbors(queue[head], v.dimensions, [&](unsigned next) {
      if (selected[next] || !allowed(next)) return;
      if (radiusMm > 0) {
        const auto delta = toPatient * glm::vec3(coordinates(next, v.dimensions) - *seed);
        if (glm::dot(delta, delta) > radiusSquared) return;
      }
      selected[next] = 1;
      queue.push_back(next);
    });
  return selected;
}

LesionReference medicalLabelComponent(const MedicalVolume &source, glm::ivec3 seed, unsigned label) {
  const auto size = gridSize(source.dimensions);
  require(source.labels.size() == size && inside(seed, source.dimensions) && label > 0 && label <= 255,
          "Invalid annotated lesion seed/label");
  const auto first = index(seed, source.dimensions);
  require(source.labels[first] == label, "Reference seed does not have the requested label");
  LesionReference reference{source.dimensions, seed, label, {first}};
  std::vector<uint8_t> visited(size, 0); visited[first] = 1;
  for (std::size_t head = 0; head < reference.sourceIds.size(); ++head)
    neighbors(reference.sourceIds[head], source.dimensions, [&](unsigned next) {
      if (!visited[next] && source.labels[next] == label) {
        visited[next] = 1; reference.sourceIds.push_back(next);
      }
    });
  std::sort(reference.sourceIds.begin(), reference.sourceIds.end());
  return reference;
}

SelectionMetrics evaluateMedicalSelection(const MedicalVolume &source, const OrganVolume &v,
    const std::vector<uint8_t> &selection, const LesionReference &reference) {
  validate(v);
  require(gridSize(source.dimensions) == source.labels.size() && reference.dimensions == source.dimensions &&
      selection.size() == v.mask.size() && !reference.sourceIds.empty(), "Study reference/selection mismatch");
  require(glm::all(glm::greaterThanEqual(v.offset, glm::ivec3(0))) &&
      glm::all(glm::lessThanEqual(v.dimensions, source.dimensions - v.offset)), "Study crop outside original CT");
  require(std::is_sorted(reference.sourceIds.begin(), reference.sourceIds.end()) &&
      std::adjacent_find(reference.sourceIds.begin(), reference.sourceIds.end()) == reference.sourceIds.end(),
      "Reference IDs must be sorted and unique");
  std::vector<uint8_t> referenceMask(v.mask.size(), 0);
  SelectionMetrics metrics;
  metrics.reference = reference.sourceIds.size();
  for (auto id : reference.sourceIds) {
    require(id < source.labels.size() && source.labels[id] == reference.label, "Reference no longer matches annotations");
    const auto p = coordinates(id, source.dimensions) - v.offset;
    if (inside(p, v.dimensions)) {
      const auto local = index(p, v.dimensions);
      if (v.mask[local]) { referenceMask[local] = 1; ++metrics.referenceInDomain; }
    }
  }
  for (unsigned i = 0; i < selection.size(); ++i) if (selection[i]) {
    require(v.mask[i] != 0, "Selection contains a sample outside the domain");
    ++metrics.selected; metrics.intersection += referenceMask[i] != 0;
  }
  metrics.voxelMm3 = std::abs(glm::determinant(glm::dmat3(source.voxelToPatient)));
  require(std::isfinite(metrics.voxelMm3) && metrics.voxelMm3 > 0, "Invalid physical voxel transform");
  metrics.coverage = double(metrics.intersection)/metrics.reference;
  metrics.coverageInDomain = metrics.referenceInDomain ? double(metrics.intersection)/metrics.referenceInDomain : 0;
  metrics.dice = 2.*metrics.intersection/(metrics.selected + metrics.reference);
  metrics.domainFraction = double(metrics.referenceInDomain)/metrics.reference;
  if (metrics.selected) metrics.purity = double(metrics.intersection)/metrics.selected;
  return metrics;
}

std::string medicalStudyFingerprint(const MedicalVolume &source) {
  require(gridSize(source.dimensions) == source.density.size() && source.labels.size() == source.density.size(),
          "Cannot fingerprint inconsistent study source");
  std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> context(EVP_MD_CTX_new(), EVP_MD_CTX_free);
  if (!context || EVP_DigestInit_ex(context.get(), EVP_sha256(), nullptr) != 1)
    throw std::runtime_error("Cannot initialize study fingerprint");
  const auto add = [&](const void *p, std::size_t n) {
    if (n && EVP_DigestUpdate(context.get(), p, n) != 1) throw std::runtime_error("Cannot hash study source");
  };
  constexpr char version[] = "medical-study-source-v1";
  add(version, sizeof(version));
  for (int a = 0; a < 3; ++a) add(&source.dimensions[a], sizeof(int));
  for (int c = 0; c < 4; ++c) for (int r = 0; r < 4; ++r) add(&source.voxelToPatient[c][r], sizeof(float));
  add(source.density.data(), source.density.size()*sizeof(float)); add(source.labels.data(), source.labels.size());
  std::array<unsigned char, 32> digest{}; unsigned size = 0;
  if (EVP_DigestFinal_ex(context.get(), digest.data(), &size) != 1 || size != digest.size())
    throw std::runtime_error("Cannot finalize study fingerprint");
  std::string result;
  for (auto b : digest) { result += "0123456789abcdef"[b >> 4]; result += "0123456789abcdef"[b & 15]; }
  return result;
}

StudyRecord captureMedicalStudy(const MedicalVolume &source, const OrganVolume &v,
    const std::vector<uint8_t> &selection, const LesionReference &reference,
    StudyProtocol protocol, const std::string &datasetDirectory, const std::string &fingerprint) {
  require(inside(protocol.seed, source.dimensions), "Study seed outside original CT");
  require(inside(protocol.seed - v.offset, v.dimensions), "Study seed outside analysis box");
  StudyRecord record;
  record.metrics = evaluateMedicalSelection(source, v, selection, reference);
  record.capturedAt = utcNow(); record.datasetDirectory = datasetDirectory;
  record.caseNumber = source.caseNumber; record.ctFile = source.ctFile; record.labelsFile = source.labelsFile;
  record.sourceFingerprint = fingerprint;
  record.sourceDimensions = source.dimensions; record.cropOffset = v.offset; record.cropDimensions = v.dimensions;
  record.referenceSeed = reference.seed; record.referenceLabel = reference.label;
  record.referenceAnchor = reference.sourceIds.front(); record.protocol = std::move(protocol);
  for (unsigned i = 0; i < selection.size();) {
    if (!selection[i]) { ++i; continue; }
    const auto first = i;
    while (i < selection.size() && selection[i]) ++i;
    record.selectionRuns.emplace_back(first, i - first);
  }
  return record;
}

std::filesystem::path exportMedicalStudy(const std::vector<StudyRecord> &records,
                                        const std::filesystem::path &directory) {
  require(!records.empty() && !directory.empty(), "No study rows/export directory");
  std::filesystem::create_directories(directory);
  auto pattern = (directory / ".study-XXXXXX").string();
  std::vector<char> name(pattern.begin(), pattern.end()); name.push_back('\0');
  require(mkdtemp(name.data()) != nullptr, "Cannot create study export directory");
  struct Cleanup {
    std::filesystem::path path;
    ~Cleanup() {
      if (path.empty()) return;
      std::error_code e;
      std::filesystem::remove(path / "results.csv", e); std::filesystem::remove(path / "results.json", e);
      std::filesystem::remove(path, e);
    }
  } cleanup{std::filesystem::path(name.data())};
  std::ofstream csv(cleanup.path / "results.csv"), json(cleanup.path / "results.json");
  if (!csv || !json) throw std::runtime_error("Cannot open study export files");
  const auto header = fields(records.front());
  for (std::size_t i = 0; i < header.size(); ++i) csv << (i ? "," : "") << csvString(header[i].name);
  csv << '\n';
  json << "{\"schema\":\"medical-study-v1\",\"connectivity\":6,\"records\":[";
  for (std::size_t row = 0; row < records.size(); ++row) {
    const auto &record = records[row];
    const auto values = fields(record);
    json << (row ? ",\n{" : "\n{");
    for (std::size_t i = 0; i < values.size(); ++i) {
      csv << (i ? "," : "") << csvString(values[i].csv);
      json << (i ? "," : "") << jsonString(values[i].name) << ':' << values[i].json;
    }
    csv << '\n';
    json << ",\"region_ids\":[";
    for (std::size_t i = 0; i < record.protocol.regionIds.size(); ++i)
      json << (i ? "," : "") << record.protocol.regionIds[i];
    json << "],\"selection_runs\":[";
    for (std::size_t i = 0; i < record.selectionRuns.size(); ++i)
      json << (i ? "," : "") << '[' << record.selectionRuns[i].first << ',' << record.selectionRuns[i].second << ']';
    json << "]}";
  }
  json << "\n]}\n";
  csv.close(); json.close();
  if (!csv || !json) throw std::runtime_error("Study export write failed");
  const auto finalPath = directory / cleanup.path.filename().string().substr(1);
  require(!std::filesystem::exists(finalPath), "Study export destination already exists");
  std::filesystem::rename(cleanup.path, finalPath);
  cleanup.path.clear();
  return finalPath;
}
} // namespace topology
