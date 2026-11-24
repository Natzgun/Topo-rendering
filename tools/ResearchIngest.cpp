#include "topology/medical/BasinPartition.hpp"

#include <openssl/evp.h>
#include <algorithm>
#include <array>
#include <charconv>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string_view>

using namespace topology;
namespace {
std::string json(std::string_view s) {
  std::string out = "\"";
  constexpr char hex[] = "0123456789abcdef";
  for (unsigned char c : s) {
    if (c == '\\' || c == '"') out += '\\';
    if (c < 32) { out += "\\u00"; out += hex[c >> 4]; out += hex[c & 15]; }
    else out += char(c);
  }
  return out + '"';
}
class Sha256 {
  std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> ctx_{EVP_MD_CTX_new(), EVP_MD_CTX_free};
public:
  Sha256() {
    if (!ctx_ || EVP_DigestInit_ex(ctx_.get(), EVP_sha256(), nullptr) != 1)
      throw std::runtime_error("SHA-256 initialization failed");
  }
  void add(const void *data, std::size_t count) {
    if (EVP_DigestUpdate(ctx_.get(), data, count) != 1) throw std::runtime_error("SHA-256 update failed");
  }
  std::string finish() {
    std::array<unsigned char, 32> bytes{};
    unsigned length = 0;
    if (EVP_DigestFinal_ex(ctx_.get(), bytes.data(), &length) != 1 || length != bytes.size())
      throw std::runtime_error("SHA-256 finalization failed");
    std::string result;
    for (auto b : bytes) { result += "0123456789abcdef"[b >> 4]; result += "0123456789abcdef"[b & 15]; }
    return result;
  }
};
int integer(std::string_view s) {
  int value = 0;
  const auto r = std::from_chars(s.data(), s.data() + s.size(), value);
  if (r.ec != std::errc{} || r.ptr != s.data() + s.size()) throw std::invalid_argument("Invalid integer");
  return value;
}
std::ostream &vec(std::ostream &out, glm::ivec3 v) { return out << '[' << v.x << ',' << v.y << ',' << v.z << ']'; }
void preview(const ResearchSeries &s, const std::vector<uint8_t> &labels, int k,
             const std::filesystem::path &path) {
  if (k < 0 || k >= s.dimensions.z) throw std::invalid_argument("Slice outside source");
  if (std::filesystem::exists(path)) throw std::invalid_argument("Preview destination already exists");
  const auto plane = std::size_t(s.dimensions.x) * s.dimensions.y;
  const auto start = plane * k;
  const auto [lo, hi] = std::minmax_element(s.original.begin() + start, s.original.begin() + start + plane);
  std::ofstream out(path, std::ios::binary);
  out << "P6\n# Native k=" << k << " original_range=" << *lo << ' ' << *hi
      << (s.sequence == ResearchSequence::Ct ? " HU" : " original MR signal")
      << '\n' << s.dimensions.x << ' ' << s.dimensions.y << "\n255\n";
  for (int y = 0; y < s.dimensions.y; ++y) for (int x = 0; x < s.dimensions.x; ++x) {
    const auto i = start + std::size_t(y) * s.dimensions.x + x;
    const auto intensity = *hi > *lo ? (s.original[i] - double(*lo)) / (*hi - double(*lo)) : 0.;
    const auto gray = static_cast<unsigned char>(255 * intensity);
    unsigned char rgb[]{gray, gray, gray};
    if (!labels.empty() && labels[i] &&
        (!x || x == s.dimensions.x - 1 || !y || y == s.dimensions.y - 1 ||
         labels[i] != labels[i - 1] || labels[i] != labels[i + 1] ||
         labels[i] != labels[i - s.dimensions.x] || labels[i] != labels[i + s.dimensions.x])) {
      rgb[0] = 255; rgb[1] = 96; rgb[2] = 32;
    }
    out.write(reinterpret_cast<const char *>(rgb), sizeof(rgb));
  }
  out.close();
  if (!out) throw std::runtime_error("Cannot write slice preview");
}
void sourceRuns(const OrganVolume &g, std::vector<unsigned>::const_iterator first,
                std::vector<unsigned>::const_iterator last) {
  std::cout << '[';
  for (bool comma = false; first != last; comma = true) {
    const auto start = g.sourceIds.at(*first++);
    unsigned count = 1;
    while (first != last && g.sourceIds.at(*first) == start + count) { ++count; ++first; }
    std::cout << (comma ? ",[" : "[") << start << ',' << count << ']';
  }
  std::cout << ']';
}
bool vetoed(const BasinPartition &level, unsigned plus, std::optional<unsigned> minus) {
  return minus && level.owner.at(*minus) == level.owner.at(plus);
}
struct MaskArtifact { std::filesystem::path path; std::string hash; };
using MaskArtifacts = std::vector<std::optional<MaskArtifact>>;
MaskArtifacts exportBasins(const ResearchSeries &series, const OrganVolume &g,
                           const std::vector<BasinPartition> &levels, unsigned plus,
                           std::optional<unsigned> minus, const std::filesystem::path &dest) {
  MaskArtifacts artifacts(levels.size());
  if (std::none_of(levels.begin(), levels.end(), [&](const auto &level) {
        return !level.constantField && !vetoed(level, plus, minus);
      })) return artifacts;
  if (!std::filesystem::create_directory(dest))
    throw std::runtime_error("Mask directory must be new: " + dest.string());
  std::vector<std::filesystem::path> written;
  try {
    written.reserve(levels.size());
    for (std::size_t i = 0; i < levels.size(); ++i) {
      const auto &level = levels[i];
      if (level.constantField || vetoed(level, plus, minus)) continue;
      const auto &r = level.regions.at(level.owner.at(plus));
      std::vector<unsigned> ids;
      ids.reserve(r.end - r.begin);
      for (auto j = r.begin; j < r.end; ++j) ids.push_back(g.sourceIds.at(level.members.at(j)));
      auto path = dest / ("proposal-step-" + std::to_string(i) + ".nii.gz");
      writeResearchMask(series, ids, path);
      written.push_back(std::move(path));
      artifacts[i] = MaskArtifact{written.back(), researchFileSha256(written.back())};
    }
  } catch (...) {
    std::error_code error;
    for (const auto &path : written) std::filesystem::remove(path, error);
    std::filesystem::remove(dest, error);
    throw;
  }
  return artifacts;
}
void reportBasins(const OrganVolume &g, const std::vector<BasinPartition> &levels,
                  glm::ivec3 positive, std::optional<glm::ivec3> negative,
                  unsigned plus, std::optional<unsigned> minus, const MaskArtifacts &artifacts) {
  Sha256 hash;
  hash.add(g.scalar.data(), g.scalar.size() * sizeof(float));
  std::cout << "{\"backend\":\"TTK PL minimum basins (DescendingManifold, port 3)\","
               "\"toolkit_build\":" << json(TOPOLOGY_BASIN_BUILD) << ",\"threads\":1,"
               "\"gradient_sha256\":" << json(hash.finish()) << ",\"sigma_mm\":1,\"offset\":";
  vec(std::cout, g.offset) << ",\"dimensions\":";
  vec(std::cout, g.dimensions) << ",\"positive_source\":";
  vec(std::cout, positive) << ",\"negative_source\":";
  if (negative) vec(std::cout, *negative); else std::cout << "null";
  std::cout << ",\"steps\":[";
  for (std::size_t i = 0; i < levels.size(); ++i) {
    const auto &level = levels[i];
    std::cout << (i ? ",{" : "{") << "\"q\":" << level.q << ",\"threshold\":" << level.threshold
              << ",\"zero_percentile_range\":" << (level.zeroPercentileRange ? "true" : "false")
              << ",\"constant_field\":" << (level.constantField ? "true" : "false")
              << ",\"order\":" << json(level.threshold > 0 ? "simplifier_output" : "scalar_then_source_id")
              << ",\"regions\":" << level.regions.size() << ",\"interfaces\":" << level.contacts.size();
    if (!level.constantField) {
      const auto &r = level.regions[level.owner[plus]];
      std::cout << ",\"minimum_source_id\":" << r.minimumSourceId << ",\"best_source_slice\":" << r.bestSourceSlice
                << ",\"volume_mm3\":" << r.volumeMm3 << ",\"vetoed_by_negative\":"
                << (vetoed(level, plus, minus) ? "true" : "false")
                << ",\"proposal_before_veto_source_runs\":";
      sourceRuns(g, level.members.begin() + r.begin, level.members.begin() + r.end);
    }
    std::cout << ",\"proposal_nifti\":";
    if (!artifacts.empty() && artifacts[i]) {
      const auto &artifact = *artifacts[i];
      std::cout << "{\"path\":" << json(artifact.path.string()) << ",\"sha256\":" << json(artifact.hash)
                << ",\"status\":\"unreviewed_proposal\",\"outside_roi\":\"not_evaluated\"}";
    } else std::cout << "null";
    std::cout << '}';
  }
  std::cout << "],\"first_marked_leak\":";
  const auto leak = minus && !levels.front().constantField ? firstMarkedBasinLeak(levels, plus, *minus) : std::nullopt;
  if (leak) {
    std::cout << "{\"step\":" << leak->step << ",\"q\":" << levels[leak->step].q << ",\"source_slice\":"
              << negative->z << ",\"added_source_runs\":";
    sourceRuns(g, leak->added.begin(), leak->added.end());
    std::cout << ",\"lost_source_runs\":";
    sourceRuns(g, leak->lost.begin(), leak->lost.end());
    std::cout << '}';
  } else std::cout << "null";
  std::cout << '}';
}
} // namespace

int main(int argc, char **argv) {
  try {
    if (argc < 7) throw std::invalid_argument(
        "Usage: research_ingest ct|flair|mra IMAGE COLLECTION EDITION SUBJECT SPLIT\n"
        "  [--channel N] [--zero-background | --calibration-box X0 Y0 Z0 X1 Y1 Z1]\n"
        "  [--labels FILE [--label-units-mm]] [--slice K OUT.ppm]\n"
        "  [--basins-box X0 Y0 Z0 X1 Y1 Z1 --positive X Y Z [--negative X Y Z] [--export-masks NEW_DIR]]\n"
        "  SPLIT: integration, development or evaluation. Output: JSON to stdout.");
    const std::string sequence = argv[1], split = argv[6];
    if (split != "integration" && split != "development" && split != "evaluation")
      throw std::invalid_argument("Invalid subject split");
    const auto modality = sequence == "ct" ? ResearchSequence::Ct : sequence == "flair" ? ResearchSequence::Flair
        : sequence == "mra" ? ResearchSequence::Mra : throw std::invalid_argument("Unknown sequence");
    std::optional<unsigned> channel;
    std::optional<VolumeBox> box, roi;
    std::optional<glm::ivec3> positive, negative;
    bool zero = false, labelMm = false;
    std::filesystem::path labelPath, slicePath, maskDir;
    int k = -1;
    for (int i = 7; i < argc;) {
      const std::string opt = argv[i++];
      const auto next = [&]() -> const char * {
        if (i == argc) throw std::invalid_argument("Missing value for " + opt);
        return argv[i++];
      };
      if (opt == "--channel" && !channel) {
        const auto c = integer(next());
        if (c < 0) throw std::invalid_argument("Negative channel index");
        channel = c;
      } else if (opt == "--positive" && !positive) {
        positive = glm::ivec3{integer(next()), integer(next()), integer(next())};
      } else if (opt == "--negative" && !negative) {
        negative = glm::ivec3{integer(next()), integer(next()), integer(next())};
      } else if (opt == "--zero-background" && !zero) zero = true;
      else if (opt == "--label-units-mm" && !labelMm) labelMm = true;
      else if (opt == "--labels" && labelPath.empty()) labelPath = next();
      else if (opt == "--export-masks" && maskDir.empty()) maskDir = next();
      else if (opt == "--slice" && slicePath.empty()) { k = integer(next()); slicePath = next(); }
      else if ((opt == "--calibration-box" && !box) || (opt == "--basins-box" && !roi)) {
        VolumeBox b;
        for (int a = 0; a < 3; ++a) b.low[a] = integer(next());
        for (int a = 0; a < 3; ++a) b.high[a] = integer(next());
        (opt == "--calibration-box" ? box : roi) = b;
      } else throw std::invalid_argument("Unknown or duplicate option: " + opt);
    }
    if (labelMm && labelPath.empty()) throw std::invalid_argument("--label-units-mm requires --labels");
    const auto series = loadResearchSeries(argv[2], modality, channel);
    const auto norm = calibrateResearchSeries(series, box, zero);
    if (bool(roi) != bool(positive) || (negative && (!positive || *negative == *positive)))
      throw std::invalid_argument("Basin sweep requires an ROI plus a positive mark and optionally a distinct negative mark");
    if (!maskDir.empty() && !roi) throw std::invalid_argument("--export-masks requires a basin sweep");
    std::optional<OrganVolume> edgeField;
    std::vector<BasinPartition> levels;
    unsigned plus = 0;
    std::optional<unsigned> minus;
    if (roi) {
      if (!basinBackendAvailable()) throw std::runtime_error("TTK basin backend unavailable");
      const auto inBox = [&](glm::ivec3 p) {
        return glm::all(glm::greaterThanEqual(p, roi->low)) && glm::all(glm::lessThan(p, roi->high));
      };
      if (!inBox(*positive) || (negative && !inBox(*negative)))
        throw std::invalid_argument("Both marks must lie inside the analysis ROI");
      edgeField = researchEdgeField(series, *roi, norm);
      plus = edgeField->index(*positive - roi->low);
      if (negative) minus = edgeField->index(*negative - roi->low);
      for (const double q : {0., .02, .05, .10}) levels.push_back(minimumBasins(*edgeField, q));
    }
    const auto imageHash = researchFileSha256(series.image);
    Sha256 decoded, normalized;
    decoded.add(series.original.data(), series.original.size() * sizeof(float));
    for (auto value : series.original) {
      const auto s = norm.apply(value);
      normalized.add(&s, sizeof(s));
    }
    std::vector<uint8_t> labels;
    std::string labelHash;
    if (!labelPath.empty()) {
      labels = loadResearchLabels(series, labelPath, labelMm);
      labelHash = researchFileSha256(labelPath);
    }
    if (!slicePath.empty()) preview(series, labels, k, slicePath);
    const auto artifacts = maskDir.empty() ? MaskArtifacts{} :
        exportBasins(series, *edgeField, levels, plus, minus, maskDir);
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10)
              << "{\n  \"schema\":\"research-ingest-v1\",\n  \"collection\":" << json(argv[3])
              << ",\n  \"edition\":" << json(argv[4]) << ",\n  \"subject\":" << json(argv[5])
              << ",\n  \"split\":" << json(split) << ",\n  \"sequence\":" << json(sequence)
              << ",\n  \"modality\":" << json(modality == ResearchSequence::Ct ? "CT" : "MR")
              << ",\n  \"original_unit\":" << json(modality == ResearchSequence::Ct ? "HU" : "original signal")
              << ",\n  \"field_unit\":" << json(modality == ResearchSequence::Ct ? "HU" : "normalized signal")
              << ",\n  \"image\":" << json(series.image.string()) << ",\n  \"image_sha256\":" << json(imageHash)
              << ",\n  \"decoded_float32_le_sha256\":" << json(decoded.finish())
              << ",\n  \"field_float32_le_sha256\":" << json(normalized.finish())
              << ",\n  \"channel\":" << (channel ? std::to_string(*channel) : "null") << ",\n  \"dimensions\":";
    vec(std::cout, series.dimensions) << ",\n  \"affine_mm_rows\":[";
    for (int r = 0; r < 4; ++r) {
      std::cout << (r ? ",[" : "[");
      for (int c = 0; c < 4; ++c) std::cout << (c ? "," : "") << series.voxelToPatient[c][r];
      std::cout << ']';
    }
    std::cout << "],\n  \"calibration\":{\"support\":" << json(zero ? "nonzero_source" : box ? "manual_box" : "none")
              << ",\"samples\":" << norm.samples << ",\"median\":" << norm.median << ",\"iqr\":" << norm.iqr;
    if (box) {
      vec(std::cout << ",\"low\":", box->low);
      vec(std::cout << ",\"high_exclusive\":", box->high);
    }
    std::cout << "},\n  \"orientation_check\":";
    if (labels.empty()) std::cout << "null";
    else {
      std::array<std::size_t, 256> counts{};
      for (auto label : labels) ++counts[label];
      std::cout << "{\"labels\":" << json(labelPath.string()) << ",\"sha256\":" << json(labelHash)
                << ",\"allowed_missing_units_as_mm\":" << (labelMm ? "true" : "false") << ",\"counts\":{";
      bool comma = false;
      for (unsigned i = 0; i < counts.size(); ++i) if (counts[i]) {
        std::cout << (comma ? "," : "") << '"' << i << "\":" << counts[i];
        comma = true;
      }
      std::cout << "}}";
    }
    std::cout << ",\n  \"basin_sweep\":";
    if (edgeField) reportBasins(*edgeField, levels, *positive, negative, plus, minus, artifacts);
    else std::cout << "null";
    std::cout << ",\n  \"eligible_for_scoring\":false\n}\n";
    return std::cout ? 0 : 1;
  } catch (const std::exception &e) {
    std::cerr << "research_ingest: " << e.what() << '\n';
    return 1;
  }
}
