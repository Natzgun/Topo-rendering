#include "topology/medical/BasinPartition.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <fstream>
#include <memory>
#include <openssl/evp.h>

namespace topology {
namespace {
void validateBox(const ResearchSeries &series, const VolumeBox &box) {
  for (int a = 0; a < 3; ++a)
    if (box.low[a] < 0 || box.high[a] <= box.low[a] || box.high[a] > series.dimensions[a])
      throw std::invalid_argument("Box must lie inside the source (low inclusive, high exclusive)");
  const auto d = series.dimensions;
  if (std::size_t(d.x) * d.y * d.z != series.original.size() ||
      series.original.size() > std::numeric_limits<unsigned>::max())
    throw std::invalid_argument("Inconsistent research series size");
}
template<class F> void forBox(const ResearchSeries &series, const VolumeBox &box, F visit) {
  for (int z = box.low.z; z < box.high.z; ++z)
    for (int y = box.low.y; y < box.high.y; ++y) {
      auto id = (std::size_t(z) * series.dimensions.y + y) * series.dimensions.x + box.low.x;
      for (int x = box.low.x; x < box.high.x; ++x, ++id)
        visit(static_cast<unsigned>(id), series.original[id]);
    }
}
} // namespace

std::string researchFileSha256(const std::filesystem::path &path) {
  std::ifstream file(path, std::ios::binary);
  std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> ctx(EVP_MD_CTX_new(), EVP_MD_CTX_free);
  if (!file || !ctx || EVP_DigestInit_ex(ctx.get(), EVP_sha256(), nullptr) != 1)
    throw std::runtime_error("Cannot initialize SHA-256 for " + path.string());
  std::array<char, 65536> bytes{};
  while (file.read(bytes.data(), bytes.size()) || file.gcount())
    if (EVP_DigestUpdate(ctx.get(), bytes.data(), file.gcount()) != 1)
      throw std::runtime_error("SHA-256 update failed");
  std::array<unsigned char, 32> digest{};
  unsigned length = 0;
  if (file.bad() || !file.eof() || EVP_DigestFinal_ex(ctx.get(), digest.data(), &length) != 1 || length != digest.size())
    throw std::runtime_error("Cannot hash " + path.string());
  std::string result;
  for (auto b : digest) { result += "0123456789abcdef"[b >> 4]; result += "0123456789abcdef"[b & 15]; }
  return result;
}

float ResearchNormalization::apply(float value) const {
  const auto normalized = static_cast<float>((value - median) / iqr);
  if (!std::isfinite(normalized)) throw std::runtime_error("Nonfinite normalized signal");
  return normalized;
}

ResearchNormalization calibrateResearchSeries(const ResearchSeries &series,
    std::optional<VolumeBox> calibrationBox, bool documentedZeroBackground) {
  if (series.sequence == ResearchSequence::Ct) {
    if (calibrationBox || documentedZeroBackground)
      throw std::invalid_argument("CT analysis retains native HU without MR calibration");
    return {};
  }
  const bool flair = series.sequence == ResearchSequence::Flair;
  if (flair ? !documentedZeroBackground || calibrationBox : !calibrationBox || documentedZeroBackground)
    throw std::invalid_argument(flair ? "FLAIR requires documented zero background (no calibration box)"
                                     : "MRA requires a manually defined calibration box (include zeros)");
  const auto box = calibrationBox.value_or(VolumeBox{{0, 0, 0}, series.dimensions});
  validateBox(series, box);
  std::vector<float> samples;
  forBox(series, box, [&](unsigned, float value) {
    if (std::isfinite(value) && (!flair || value != 0)) samples.push_back(value);
  });
  if (samples.empty()) throw std::runtime_error("No calibration samples");
  const auto quantile = [&](unsigned quarter) {
    const auto rank = (samples.size() * quarter + 3) / 4 - 1;
    auto middle = samples.begin() + rank;
    std::nth_element(samples.begin(), middle, samples.end());
    return double(*middle);
  };
  const auto median = quantile(2);
  const auto q1 = quantile(1), q3 = quantile(3);
  if (!(q3 > q1)) throw std::runtime_error("MR calibration IQR is zero");
  return {median, q3 - q1, samples.size()};
}

OrganVolume researchAnalysisBox(const ResearchSeries &series, const VolumeBox &box,
                                 const ResearchNormalization &normalization) {
  validateBox(series, box);
  if (series.sequence != ResearchSequence::Ct && !normalization.samples)
    throw std::invalid_argument("MR analysis requires calibration");
  OrganVolume v;
  v.dimensions = box.high - box.low;
  v.count = std::size_t(v.dimensions.x) * v.dimensions.y * v.dimensions.z;
  v.offset = box.low;
  v.voxelToPatient = series.voxelToPatient;
  v.voxelToPatient[3] = series.voxelToPatient * glm::vec4(glm::vec3(box.low), 1);
  v.density.reserve(v.count);
  v.scalar.reserve(v.count);
  v.sourceIds.reserve(v.count);
  v.mask.assign(v.count, 1);
  forBox(series, box, [&](unsigned id, float value) {
    v.sourceIds.push_back(id);
    v.density.push_back(value);
    v.scalar.push_back(normalization.apply(value));
  });
  const auto [low, high] = std::minmax_element(v.scalar.begin(), v.scalar.end());
  v.minimum = *low;
  v.maximum = *high;
  return v;
}

namespace {
std::size_t index(glm::ivec3 p, glm::ivec3 size) {
  return (std::size_t(p.z) * size.y + p.y) * size.x + p.x;
}
template <typename Signal>
std::vector<double> gaussianResiduals(glm::ivec3 d, const glm::dmat3 &A, const VolumeBox &box,
                                      double sigmaMm, Signal signal) {
  if (!(sigmaMm > 0) || !std::isfinite(3 * sigmaMm)) throw std::invalid_argument("Invalid Gaussian scale");
  const auto toPhysical = glm::transpose(glm::inverse(A));
  glm::ivec3 reach{};
  for (int a = 0; a < 3; ++a) {
    const double r = std::ceil(3 * sigmaMm * glm::length(toPhysical[a]));
    if (!std::isfinite(r)) throw std::invalid_argument("Invalid physical metric");
    reach[a] = static_cast<int>(std::min(r, double(d[a] - 1)));
  }
  const auto widths = 2 * reach + 1;
  if (std::uint64_t(widths.x) * widths.y * widths.z > 1000000)
    throw std::length_error("Gaussian stencil exceeds the reference implementation budget");
  struct Sample { glm::ivec3 delta; double weight; };
  std::vector<Sample> stencil;
  for (int z = -reach.z; z <= reach.z; ++z)
    for (int y = -reach.y; y <= reach.y; ++y)
      for (int x = -reach.x; x <= reach.x; ++x) {
        const auto delta = glm::dvec3(x, y, z);
        const auto distance = glm::length(A * delta) / sigmaMm;
        if (distance <= 3) stencil.push_back({{x, y, z}, std::exp(-0.5 * distance * distance)});
      }
  const auto low = box.low, high = box.high;
  const auto size = high - low;
  const auto count = std::size_t(size.x) * size.y * size.z;
  if (std::uint64_t(count) * stencil.size() > 2000000000)
    throw std::length_error("Gaussian work exceeds the reference budget; choose a smaller ROI");
  std::vector<double> residual(count);
  for (int z = low.z; z < high.z; ++z) for (int y = low.y; y < high.y; ++y)
    for (int x = low.x; x < high.x; ++x) {
      const glm::ivec3 p{x, y, z};
      const double center = signal(index(p, d));
      double sum = 0, weight = 0;
      for (const auto &sample : stencil) {
        const auto n = p + sample.delta;
        if (glm::any(glm::lessThan(n, glm::ivec3(0))) || glm::any(glm::greaterThanEqual(n, d))) continue;
        sum += sample.weight * (signal(index(n, d)) - center);
        weight += sample.weight;
      }
      residual[index(p - low, size)] = sum / weight;
    }
  return residual;
}
} // namespace

void applyLocalContrast(OrganVolume &crop, const MedicalVolume &source, const VolumeBox &box) {
  constexpr double sigmaMm = 5;
  const auto residual = gaussianResiduals(source.dimensions, glm::dmat3(source.voxelToPatient), box,
      sigmaMm, [&](std::size_t id) { return source.density[id]; });
  crop.scalar.resize(residual.size());
  std::transform(residual.begin(), residual.end(), crop.scalar.begin(), [](double value) {
    const auto f = static_cast<float>(-value);
    if (!std::isfinite(f)) throw std::runtime_error("Nonfinite local contrast");
    return f == 0 ? 0.f : f;
  });
  const auto [low, high] = std::minmax_element(crop.scalar.begin(), crop.scalar.end());
  crop.minimum = *low; crop.maximum = *high;
}

OrganVolume researchEdgeField(const ResearchSeries &series, const VolumeBox &box,
                              const ResearchNormalization &normalization, double sigmaMm) {
  auto result = researchAnalysisBox(series, box, normalization);
  const auto d = series.dimensions;
  const auto toPhysical = glm::transpose(glm::inverse(glm::dmat3(series.voxelToPatient)));
  const auto low = glm::max(box.low - 1, glm::ivec3(0)), high = glm::min(box.high + 1, d);
  const auto size = high - low;
  const auto signal = [&](std::size_t id) { return normalization.apply(series.original[id]); };
  auto smooth = gaussianResiduals(d, glm::dmat3(series.voxelToPatient), {low, high}, sigmaMm, signal);
  for (int z = low.z; z < high.z; ++z) for (int y = low.y; y < high.y; ++y)
    for (int x = low.x; x < high.x; ++x) {
      const glm::ivec3 p{x, y, z};
      smooth[index(p - low, size)] = double(signal(index(p, d))) + smooth[index(p - low, size)];
    }
  for (unsigned id = 0; id < result.count; ++id) {
    const auto p = result.coordinates(id) + box.low;
    glm::dvec3 derivative(0);
    for (int a = 0; a < 3; ++a) if (d[a] > 1) {
      auto before = p, after = p;
      before[a] = std::max(0, p[a] - 1);
      after[a] = std::min(d[a] - 1, p[a] + 1);
      derivative[a] = (smooth[index(after - low, size)] - smooth[index(before - low, size)]) / (after[a] - before[a]);
    }
    result.scalar[id] = static_cast<float>(glm::length(toPhysical * derivative));
    if (!std::isfinite(result.scalar[id])) throw std::runtime_error("Nonfinite physical gradient");
  }
  const auto [min, max] = std::minmax_element(result.scalar.begin(), result.scalar.end());
  result.minimum = *min;
  result.maximum = *max;
  return result;
}
std::optional<BasinLeak> firstMarkedBasinLeak(const std::vector<BasinPartition> &levels,
                                             unsigned positive, unsigned negative) {
  if (levels.empty() || positive == negative)
    throw std::invalid_argument("Basin sweep requires levels and distinct marks");
  const auto &first = levels.front();
  if (first.q != 0) throw std::invalid_argument("Basin sweep must start at q=0");
  for (std::size_t i = 0; i < levels.size(); ++i) {
    const auto &level = levels[i];
    if (level.dimensions != first.dimensions || level.offset != first.offset ||
        level.owner.size() != first.owner.size() || positive >= level.owner.size() ||
        negative >= level.owner.size() || (i && !(level.q > levels[i - 1].q)))
      throw std::invalid_argument("Incompatible basin sweep, no boundary evidence, or marks outside ROI");
  }
  for (std::size_t i = 0; i < levels.size(); ++i) {
    const auto &current = levels[i].owner;
    const auto owner = current[positive];
    if (current[negative] != owner) continue;
    BasinLeak leak{i, {}, {}};
    if (i) {
      const auto &previous = levels[i - 1].owner;
      for (unsigned v = 0; v < current.size(); ++v) {
        const bool before = previous[v] == previous[positive], after = current[v] == owner;
        if (after && !before) leak.added.push_back(v);
        if (before && !after) leak.lost.push_back(v);
      }
    }
    return leak;
  }
  return std::nullopt;
}
} // namespace topology
