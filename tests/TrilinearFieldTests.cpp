#include "topology/medical/TrilinearField.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
bool near(double a, double b) { return std::abs(a - b) < 1e-10; }
template <class F> TrilinearCell analytic(F f) {
  std::array<double, 8> values;
  for (int i = 0; i < 8; ++i)
    values[i] = f(i & 1, (i >> 1) & 1, (i >> 2) & 1);
  return TrilinearCell(values);
}
template <class F> void rejected(F f) {
  bool failed = false;
  try {
    f();
  } catch (const std::exception &) {
    failed = true;
  }
  require(failed, "Invalid field/cell input was accepted");
}
void cellTests() {
  const auto polynomial = [](double x, double y, double z) {
    return 2 + 3*x - 4*y + 5*z + 6*x*y - 7*x*z + 8*y*z - 9*x*y*z;
  };
  const auto cell = analytic(polynomial);
  // Independent polynomial and derivative oracle, not another interpolation.
  for (double x : {0., .17, .5, 1.})
    for (double y : {0., .31, .5, 1.})
      for (double z : {0., .73, .5, 1.}) {
        const glm::dvec3 p(x, y, z);
        require(near(cell.value(p), polynomial(x, y, z)),
                "Tensor product differs from analytical trilinear polynomial");
        const auto g = cell.gradient(p);
        require(near(g.x, 3 + 6*y - 7*z - 9*y*z) &&
                    near(g.y, -4 + 6*x + 8*z - 9*x*z) &&
                    near(g.z, 5 - 7*x + 8*y - 9*x*y),
                "Trilinear derivatives differ from analytical gradient");
        const auto path = cell.bracket(p);
        require(cell.value(glm::dvec3(path.low)) <= cell.value(p) + 1e-10 &&
                    cell.value(p) <= cell.value(glm::dvec3(path.high)) + 1e-10,
                "Weber monotone endpoints do not bracket sample value");
      }
  const auto constant = analytic([](double, double, double) { return 7.; });
  const auto flat = constant.bracket({.2, .3, .4});
  require(near(constant.value(glm::dvec3(flat.low)), 7) &&
              near(constant.value(glm::dvec3(flat.high)), 7),
          "Constant axis paths must terminate deterministically");
  const auto face = analytic([](double x, double y, double z) {
    return (x - .5)*(y - .5) + z;
  });
  const auto fg = face.gradient({.5, .5, 0});
  require(near(fg.x, 0) && near(fg.y, 0) && near(fg.z, 1) &&
              face.value({.6, .6, 0}) > 0 && face.value({.6, .4, 0}) < 0,
          "Face restriction must retain its bilinear saddle");
  const auto body = analytic([](double x, double y, double z) {
    return x*y + x*z + y*z - x - y - z;
  });
  require(glm::length(body.gradient({.5, .5, .5})) < 1e-10 &&
              body.value({.6, .6, .6}) > -.75 &&
              body.value({.6, .4, .5}) < -.75,
          "Interior saddle must survive without tetrahedral substitution");
  rejected([&] { cell.value({-.01, 0, 0}); });
  rejected([&] { cell.bracket({0, 0, 1.01}); });
  rejected([] {
    std::array<double, 8> values{};
    values[3] = std::numeric_limits<double>::quiet_NaN();
    TrilinearCell invalid(values);
  });
}
void fieldTests() {
  MedicalVolume volume;
  volume.dimensions = {3, 2, 2};
  for (int z = 0; z < 2; ++z)
    for (int y = 0; y < 2; ++y)
      for (int x = 0; x < 3; ++x)
        volume.density.push_back(float(10*x + 2*y - z));
  volume.labels.assign(volume.density.size(), 0);
  volume.labels[0] = 2;
  const auto original = volume.density;
  const auto labels = volume.labels;
  const TrilinearField field(volume);
  for (int z = 0; z < 2; ++z)
    for (int y = 0; y < 2; ++y)
      for (int x = 0; x < 3; ++x)
        require(field.sample({x, y, z}).value() ==
                    original[field.vertexIndex({x, y, z})],
                "Full CT field must reproduce every native HU sample");
  require(near(field.sample({1.25, .5, .75}).value(), 12.75),
          "Labels must not remove background or other organs from the domain");
  const auto left = field.cell({0, 0, 0}), right = field.cell({1, 0, 0});
  require(near(left.value({1, .27, .63}), right.value({0, .27, .63})),
          "Shared hexahedral face must be continuous");
  require(!field.sample({-.01, 0, 0}) && !field.sample({2.01, 0, 0}) &&
              !field.sample({std::numeric_limits<double>::quiet_NaN(), 0, 0}),
          "Out-of-domain and nonfinite samples must not be clamped inside");
  rejected([&] { field.cell({2, 0, 0}); });
  rejected([&] { field.vertexIndex({3, 0, 0}); });
  require(volume.density == original && volume.labels == labels,
          "Trilinear queries changed native CT or labels");
  auto invalid = volume;
  invalid.dimensions.z = 1;
  rejected([&] { TrilinearField bad(invalid); });
  invalid = volume;
  invalid.density.pop_back();
  rejected([&] { TrilinearField bad(invalid); });
  invalid = volume;
  invalid.density[0] = std::numeric_limits<float>::infinity();
  rejected([&] { TrilinearField bad(invalid); });
}
} // namespace
int main(int argc, char **argv) {
  try {
    cellTests();
    fieldTests();
    if (argc == 2) {
      const auto volume = loadMedicalVolume(argv[1]);
      const TrilinearField field(volume);
      const auto last = volume.dimensions - 1;
      require(field.sample({0, 0, 0}).value() == volume.density.front() &&
                  field.sample(glm::dvec3(last)).value() == volume.density.back(),
              "Real CT boundary HU changed");
      for (std::size_t i = 0; i < volume.density.size(); i += 4093) {
        const glm::ivec3 p(i % volume.dimensions.x,
                           (i / volume.dimensions.x) % volume.dimensions.y,
                           i / (std::size_t(volume.dimensions.x) *
                                volume.dimensions.y));
        require(field.vertexIndex(p) == i &&
                    field.sample(glm::dvec3(p)).value() == volume.density[i],
                "Real CT grid provenance or sampled native HU changed");
      }
      std::cout << "Full CT " << volume.dimensions.x << 'x' << volume.dimensions.y
                << 'x' << volume.dimensions.z << ": labels retained, no crop\n";
    }
    std::cout << "PASS native full-CT trilinear field and Weber monotone endpoints\n";
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
}
