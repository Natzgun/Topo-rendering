#include "topology/medical/TrilinearStationaryValues.hpp"
#include <algorithm>
#include <iostream>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
template <class F> auto values(F f) {
  std::array<double, 8> corners;
  for (int i = 0; i < 8; ++i)
    corners[i] = f(glm::dvec3(i & 1, (i >> 1) & 1, (i >> 2) & 1));
  return trilinearBodyStationaryValues(TrilinearCell(corners));
}
void check(const std::vector<TrilinearStationaryValue> &events, double value, bool continuum) {
  require(events.size() == 1 && events[0].continuum == continuum &&
              compareTrilinearCriticalValues(events[0].value, {value, 0, 0}) == 0,
          "Incorrect stationary value or isolated/continuum classification");
}
void symmetries() {
  unsigned state = 810;
  for (unsigned trial = 0; trial < 8; ++trial) {
    std::array<double, 8> corners;
    for (auto &value : corners) {
      state = state*1664525u + 1013904223u;
      value = int((state >> 16) % 15) - 7;
    }
    const auto original = trilinearBodyStationaryValues(TrilinearCell(corners));
    std::array<unsigned, 3> axes{0, 1, 2};
    do {
      for (unsigned reflection = 0; reflection < 8; ++reflection) {
        std::array<double, 8> transformed;
        for (unsigned i = 0; i < 8; ++i) {
          unsigned mapped = 0;
          for (unsigned a = 0; a < 3; ++a)
            mapped |= (((i ^ reflection) >> a) & 1) << axes[a];
          transformed[i] = corners[mapped];
        }
        const auto result = trilinearBodyStationaryValues(TrilinearCell(transformed));
        require(result.size() == original.size(), "Symmetry changed stationary-value count");
        for (unsigned i = 0; i < result.size(); ++i)
          require(result[i].continuum == original[i].continuum &&
                      compareTrilinearCriticalValues(result[i].value, original[i].value) == 0,
                  "Symmetry changed exact stationary values");
      }
    } while (std::next_permutation(axes.begin(), axes.end()));
  }
}
} // namespace
int main() {
  try {
    check(values([](glm::dvec3) { return 7.; }), 7, true);
    require(values([](glm::dvec3 p) { return p.x; }).empty(), "Monotone field has stationary values");
    check(values([](glm::dvec3 p) { return (p.x - .5)*(p.y - .5); }), 0, true);
    check(values([](glm::dvec3 p) {
      p -= .5; return p.x*p.y + p.x*p.z + p.y*p.z;
    }), 0, false);
    check(values([](glm::dvec3 p) {
      p -= .5; return p.x*(p.y + p.z);
    }), 0, true);
    require(values([](glm::dvec3 p) { return p.x*p.y; }).empty(),
            "Boundary-only stationary set reported as interior");
    check(values([](glm::dvec3 p) {
      p -= .5; return p.x*p.y*p.z;
    }), 0, true);
    check(values([](glm::dvec3 p) {
      p -= .5; return p.x*(p.y*p.z - .125);
    }), 0, true);
    require(values([](glm::dvec3 p) {
      p -= .5; return p.x*(p.y*p.z - 1);
    }).empty(), "Stationary hyperbola outside the box was retained");
    require(values([](glm::dvec3 p) {
      p -= .5; return p.x*p.y*p.z + p.x + p.y;
    }).empty(), "Inconsistent two-nonzero constraints created a saddle");
    require(values([](glm::dvec3 p) {
      p -= .5; return p.x*p.y + p.z;
    }).empty(), "Inconsistent affine gradient created a stationary line");
    check(values([](glm::dvec3 p) {
      return (p.x - .5)*(p.y - .5)*(p.z + 2);
    }), 0, true);
    require(values([](glm::dvec3 p) {
      return (p.x - .5)*(p.y + 2)*(p.z + 2);
    }).empty(), "Exterior stationary axes were retained");
    const auto irrational = values([](glm::dvec3 p) {
      p -= .5; return p.x*p.y*p.z - .125*(p.x + p.y + p.z);
    });
    require(irrational.size() == 2 && !irrational[0].continuum && !irrational[1].continuum,
            "Two isolated irrational body events were not found");
    using Rational = boost::multiprecision::cpp_rational;
    require(compareTrilinearCriticalValues(irrational[0].value, {0, Rational(-1, 4), Rational(1, 8)}) == 0 &&
                compareTrilinearCriticalValues(irrational[1].value, {0, Rational(1, 4), Rational(1, 8)}) == 0,
            "Irrational event value was rounded or ordered incorrectly");
    symmetries();
    std::cout << "PASS exact stationary values, isolated events and critical continua\n";
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
}
