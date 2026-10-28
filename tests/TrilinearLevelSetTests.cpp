#include "topology/medical/TrilinearLevelSet.hpp"
#include <algorithm>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
template <class F> TrilinearCell analytic(F f) {
  std::array<double, 8> values;
  for (int i = 0; i < 8; ++i)
    values[i] = f(glm::dvec3(i & 1, (i >> 1) & 1, (i >> 2) & 1));
  return TrilinearCell(values);
}
void check(const TrilinearCell &cell, double level, unsigned expected) {
  const auto result = trilinearLevelConnectivity(cell, level);
  require(result.count == expected, "Unexpected analytical level component count");
  for (int axis = 0; axis < 2; ++axis) {
    const auto other = trilinearLevelConnectivity(cell, level, axis);
    require(result.component == other.component && result.count == other.count,
            "Level components depend on projection axis");
  }
}
void fixtures() {
  const auto plane = analytic([](glm::dvec3 p) { return p.x; });
  for (double t : {0., .5, 1.})
    check(plane, t, 1);
  check(plane, -1, 0);
  const auto hyperbolas = analytic([](glm::dvec3 p) {
    return (p.x - .5)*(p.y - .5);
  });
  check(hyperbolas, .125, 2);
  check(hyperbolas, -.125, 2);
  check(hyperbolas, 0, 1);
  check(hyperbolas, std::numeric_limits<double>::denorm_min(), 2);
  const auto crossing = analytic([](glm::dvec3 p) {
    return (p.x - .5)*(p.y - .5)*(p.z - .5);
  });
  check(crossing, .0625, 4);
  check(crossing, -.0625, 4);
  check(crossing, 0, 1);
  const auto cone = analytic([](glm::dvec3 p) {
    p -= .5;
    return p.x*p.y + p.x*p.z + p.y*p.z;
  });
  check(cone, .125, 2);
  check(cone, -.125, 1);
  check(cone, 0, 1);
  const auto constant = analytic([](glm::dvec3) { return 7.; });
  check(constant, 7, 1);
  check(constant, 6, 0);
  for (int badAxis : {-1, 3}) {
    bool rejected = false;
    try { trilinearLevelConnectivity(plane, 0, badAxis); }
    catch (const std::invalid_argument &) { rejected = true; }
    require(rejected, "Invalid level projection axis accepted");
  }
  bool rejected = false;
  try { trilinearLevelConnectivity(plane, std::numeric_limits<double>::infinity()); }
  catch (const std::invalid_argument &) { rejected = true; }
  require(rejected, "Nonfinite level accepted");
}
void corpus() {
  for (unsigned code = 0; code < 6561; ++code) {
    unsigned digits = code;
    std::array<double, 8> values;
    for (auto &value : values) {
      value = int(digits % 3) - 1;
      digits /= 3;
    }
    const TrilinearCell cell(values);
    const auto result = trilinearLevelConnectivity(cell, 0);
    for (int axis = 0; axis < 2; ++axis) {
      const auto other = trilinearLevelConnectivity(cell, 0, axis);
      require(result.count == other.count && result.component == other.component,
              "Ternary level corpus projection disagreement");
    }
  }
}
void symmetries() {
  unsigned state = 1507;
  for (unsigned trial = 0; trial < 8; ++trial) {
    std::array<double, 8> values;
    for (auto &value : values) {
      state = state*1664525u + 1013904223u;
      value = int((state >> 16) % 31) - 15;
    }
    const auto original = trilinearLevelConnectivity(TrilinearCell(values), .5);
    std::array<unsigned, 3> axes{0, 1, 2};
    do {
      for (unsigned reflection = 0; reflection < 8; ++reflection) {
        std::array<double, 8> transformed;
        const auto vertex = [&](unsigned i) {
          unsigned mapped = 0;
          for (unsigned a = 0; a < 3; ++a)
            mapped |= (((i ^ reflection) >> a) & 1) << axes[a];
          return mapped;
        };
        for (unsigned i = 0; i < 8; ++i)
          transformed[i] = values[vertex(i)];
        const auto result = trilinearLevelConnectivity(TrilinearCell(transformed), .5);
        require(result.count == original.count, "Symmetry changed level component count");
        std::array<unsigned, 12> mapping;
        for (unsigned edge = 0; edge < 12; ++edge) {
          const unsigned a = edge / 4, b = (a + 1) % 3, c = (a + 2) % 3;
          const unsigned low = (((edge % 4) & 1) << b) | (((edge % 4) >> 1) << c);
          const unsigned mapped = vertex(low);
          const unsigned axis = axes[a];
          mapping[edge] = 4*axis + ((mapped >> ((axis + 1) % 3)) & 1) +
                          2*((mapped >> ((axis + 2) % 3)) & 1);
        }
        for (unsigned a = 0; a < 12; ++a) {
          require((result.component[a] < 0) == (original.component[mapping[a]] < 0),
                  "Symmetry changed level edge activity");
          for (unsigned b = 0; b < 12; ++b)
            require((result.component[a] == result.component[b]) ==
                        (original.component[mapping[a]] == original.component[mapping[b]]),
                    "Symmetry changed level edge equivalence");
        }
      }
    } while (std::next_permutation(axes.begin(), axes.end()));
  }
}
} // namespace
int main() {
  try {
    fixtures();
    corpus();
    symmetries();
    std::cout << "PASS exact isosurface fixtures and 6561 ternary cells, three projections\n";
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
}
