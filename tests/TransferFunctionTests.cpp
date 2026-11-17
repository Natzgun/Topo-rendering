#include "topology/graphics/TransferFunction.hpp"
#include <iostream>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
bool near(float a, float b) { return std::abs(a - b) < 1e-6f; }
} // namespace

int main() {
  TransferFunction tf;
  require(tf.sample(-1) == tf.points.front(), "Clamp below window");
  require(tf.sample(2) == tf.points.back(), "Clamp above window");
  for (std::size_t i = 0; i < tf.points.size(); ++i)
    require(tf.sample(float(i) / 4) == tf.points[i], "Exact control points");
  require(tf.sample(0.125f) == (tf.points[0] + tf.points[1]) * 0.5f,
          "Linear color and extinction interpolation");
  const auto table = tf.table();
  require(table.front() == tf.points.front() &&
              table.back() == tf.points.back(),
          "LUT endpoints");
  for (const auto &entry : table)
    require(std::isfinite(entry.a) && entry.a >= 0 && entry.a <= 1,
            "Finite nonnegative extinction");
  require(TransferFunction::opacity(0, 10, 1) == 0, "Transparent interval");
  require(TransferFunction::opacity(1, 10, 0) == 0, "Global opacity zero");
  require(TransferFunction::opacity(1, 0, 1) == 0, "Zero segment length");
  const float half = TransferFunction::opacity(0.2f, 0.5f, 0.35f);
  require(near(1 - (1 - half) * (1 - half),
               TransferFunction::opacity(0.2f, 1, 0.35f)),
          "Composition invariant under step subdivision");
  float transmission = 1;
  for (float distance : {0.5f, 0.5f, 0.2f})
    transmission *= 1 - TransferFunction::opacity(0.2f, distance, 1);
  require(near(1 - transmission, TransferFunction::opacity(0.2f, 1.2f, 1)),
          "Partial final segment uses actual length");
  tf.points[1].a = 0;
  require(tf.sample(0.125f).a == 0, "Editable transparent interval");
  const auto anatomical = TransferFunction::softTissue();
  require(anatomical.points.front().a == 0 && anatomical.sample(.5f).a > .2f,
          "Soft-tissue appearance must suppress low HU and reduce tissue haze");
  for (const auto &entry : anatomical.table())
    for (int c = 0; c < 4; ++c)
      require(std::isfinite(entry[c]) && entry[c] >= 0 && entry[c] <= 1,
              "Appearance preset must produce bounded finite material values");
  tf.domain = TransferFunction::Domain{50, 100};
  const auto fixed = tf.sampleScalar(75, 40, 400);
  require(fixed == tf.sample(.75f) && tf.sampleScalar(75, -600, 1500) == fixed,
          "Pinned scalar knots must not move with the shared display window");
  tf.domain = TransferFunction::Domain{0, 0};
  bool invalidDomain = false;
  try { tf.sampleScalar(75, 40, 400); }
  catch (const std::invalid_argument &) { invalidDomain = true; }
  require(invalidDomain, "Invalid local domain accepted");
  std::cout << "Transfer function invariants passed\n";
}
