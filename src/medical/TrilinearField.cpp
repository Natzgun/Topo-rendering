#include "topology/medical/TrilinearField.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace topology {
namespace {
void requireLocal(glm::dvec3 p) {
  for (int a = 0; a < 3; ++a)
    if (!std::isfinite(p[a]) || p[a] < 0 || p[a] > 1)
      throw std::out_of_range("Trilinear cell coordinates must be in [0,1]");
}
} // namespace

TrilinearCell::TrilinearCell(std::array<double, 8> values) : values_(values) {
  for (double v : values_)
    if (!std::isfinite(v))
      throw std::invalid_argument("Nonfinite trilinear scalar");
}
double TrilinearCell::value(glm::dvec3 p) const {
  requireLocal(p);
  // Tensor-product interpolation; native corners are reproduced exactly.
  const auto mix = [](double a, double b, double t) {
    return (1 - t) * a + t * b;
  };
  return mix(mix(mix(values_[0], values_[1], p.x),
                 mix(values_[2], values_[3], p.x), p.y),
             mix(mix(values_[4], values_[5], p.x),
                 mix(values_[6], values_[7], p.x), p.y), p.z);
}
glm::dvec3 TrilinearCell::gradient(glm::dvec3 p) const {
  requireLocal(p);
  glm::dvec3 result(0);
  for (int i = 0; i < 8; ++i)
    for (int a = 0; a < 3; ++a) {
      double weight = (i & (1 << a)) ? 1 : -1;
      for (int b = 0; b < 3; ++b)
        if (b != a)
          weight *= (i & (1 << b)) ? p[b] : 1 - p[b];
      result[a] += weight * values_[i];
    }
  return result;
}
TrilinearCell::Bracket TrilinearCell::bracket(glm::dvec3 p) const {
  requireLocal(p);
  auto low = p, high = p;
  low.x = 0;
  high.x = 1;
  if (value(low) > value(high))
    std::swap(low, high);
  for (int a = 1; a < 3; ++a) {
    auto candidate = low;
    low[a] = 0;
    candidate[a] = 1;
    if (value(low) > value(candidate))
      low = candidate;
    candidate = high;
    high[a] = 0;
    candidate[a] = 1;
    if (value(high) < value(candidate))
      high = candidate;
  }
  return {glm::ivec3(low), glm::ivec3(high)};
}

TrilinearField::TrilinearField(const MedicalVolume &volume) : volume_(volume) {
  std::size_t count = 1;
  for (int a = 0; a < 3; ++a) {
    const int n = volume.dimensions[a];
    if (n < 2 || count > std::numeric_limits<std::size_t>::max() /
                             static_cast<std::size_t>(n))
      throw std::invalid_argument("Trilinear field requires a valid 3D grid");
    count *= static_cast<std::size_t>(n);
  }
  if (volume.density.size() != count)
    throw std::invalid_argument("Trilinear field dimensions/data mismatch");
  for (float v : volume.density)
    if (!std::isfinite(v))
      throw std::invalid_argument("Nonfinite CT scalar");
}
std::size_t TrilinearField::vertexIndex(glm::ivec3 p) const {
  const auto dims = dimensions();
  for (int a = 0; a < 3; ++a)
    if (p[a] < 0 || p[a] >= dims[a])
      throw std::out_of_range("Trilinear vertex outside CT");
  return (static_cast<std::size_t>(p.z) * dims.y + p.y) * dims.x + p.x;
}
TrilinearCell TrilinearField::cell(glm::ivec3 lower) const {
  for (int a = 0; a < 3; ++a)
    if (lower[a] < 0 || lower[a] >= dimensions()[a] - 1)
      throw std::out_of_range("Trilinear cell outside CT");
  std::array<double, 8> values;
  for (int i = 0; i < 8; ++i)
    values[i] = volume_.density[vertexIndex(
        lower + glm::ivec3(i & 1, (i >> 1) & 1, (i >> 2) & 1))];
  return TrilinearCell(values);
}
std::optional<double> TrilinearField::sample(glm::dvec3 p) const {
  glm::ivec3 lower;
  for (int a = 0; a < 3; ++a) {
    if (!std::isfinite(p[a]) || p[a] < 0 || p[a] > dimensions()[a] - 1)
      return std::nullopt;
    lower[a] = std::min(static_cast<int>(std::floor(p[a])), dimensions()[a] - 2);
  }
  return cell(lower).value(p - glm::dvec3(lower));
}
} // namespace topology
