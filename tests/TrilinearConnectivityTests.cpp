#include "topology/medical/TrilinearConnectivity.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace topology;
namespace topology::tests {
void connectivityCorpus();
void auditExactConnectivity(const std::string &directory);
}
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
void agreement(const TrilinearCell &cell, double level, bool upper = false) {
  const auto reference = trilinearConnectivity(cell, level, upper);
  for (int axis = 0; axis < 2; ++axis) {
    const auto other = trilinearConnectivity(cell, level, upper, axis);
    require(reference.component == other.component && reference.count == other.count,
            "Exact connectivity changed with projection direction");
  }
}
void analyticTests() {
  const auto face = analytic([](glm::dvec3 p) {
    return (p.x - .25)*(p.y - .75) + p.z;
  });
  const double below = -std::numeric_limits<double>::denorm_min();
  require(trilinearConnectivity(face, below).count == 2 &&
              trilinearConnectivity(face, 0).count == 1,
          "Exact face saddle transition lost touching components");
  const auto body = analytic([](glm::dvec3 p) {
    p -= .5;
    return p.x*p.y + p.x*p.z + p.y*p.z;
  });
  require(trilinearConnectivity(body, -below, true).count == 2 &&
              trilinearConnectivity(body, 0, true).count == 1,
          "Exact body saddle transition was rounded or perturbed");
  const auto line = analytic([](glm::dvec3 p) {
    return (p.x - .5)*(p.y - .5);
  });
  const auto crossing = analytic([](glm::dvec3 p) {
    return (p.x - .5)*(p.y - .5)*(p.z - .5);
  });
  for (bool upper : {false, true}) {
    require(trilinearConnectivity(line, upper ? .01 : -.01, upper).count == 2 &&
                trilinearConnectivity(line, 0, upper).count == 1,
            "Stationary line connectivity was not handled at the critical level");
    require(trilinearConnectivity(crossing, upper ? .01 : -.01, upper).count == 4 &&
                trilinearConnectivity(crossing, 0, upper).count == 1,
            "Crossing stationary lines were replaced by one isolated saddle");
    for (const auto &cell : {face, body, line, crossing})
      for (double level : {-.125, 0., .125})
        agreement(cell, level, upper);
  }
  const auto constant = analytic([](glm::dvec3) { return 7.; });
  require(trilinearConnectivity(constant, 7).count == 1 &&
              trilinearConnectivity(constant, 6).count == 0 &&
              trilinearConnectivity(constant, 8, true).count == 0,
          "Constant plateau/empty domain connectivity failed");
  const auto extreme = analytic([](glm::dvec3 p) {
    return p.x == 0 ? -std::numeric_limits<double>::max()
                    : std::numeric_limits<double>::max();
  });
  agreement(extreme, 0);
  require(trilinearConnectivity(extreme, 0).count == 1,
          "Extreme finite inputs overflowed exact predicates");
}
void formerUnresolvedTests() {
  for (const auto &values : {
           std::array<double, 8>{-999,-999,-1003,-998,-995,-1000,-995,-1000},
           std::array<double, 8>{-90,-88,-95,-89,-89,-93,-81,-93}}) {
    const TrilinearCell cell(values);
    for (double level : values)
      for (bool upper : {false, true})
        agreement(cell, level, upper);
  }
}
void faceTests() {
  for (int axis = 0; axis < 3; ++axis) {
    const int u = (axis + 1) % 3, v = (axis + 2) % 3;
    const auto a = analytic([&](glm::dvec3 p) {
      return (p[u] - .25)*(p[v] - .75) + 17*(p[axis] - 1);
    });
    const auto b = analytic([&](glm::dvec3 p) {
      return (p[u] - .25)*(p[v] - .75) - 31*p[axis];
    });
    for (double level : {-.01, 0., .01})
      for (bool upper : {false, true}) {
        const auto left = trilinearFaceConnectivity(a, axis, 1, level, upper);
        const auto right = trilinearFaceConnectivity(b, axis, 0, level, upper);
        require(left.count == right.count && left.component == right.component,
                "Off-face data changed exact shared-face connectivity");
      }
  }
}
} // namespace
int main(int argc, char **argv) {
  try {
    analyticTests();
    formerUnresolvedTests();
    faceTests();
    tests::connectivityCorpus();
    if (argc == 2)
      tests::auditExactConnectivity(argv[1]);
    bool rejected = false;
    try {
      trilinearConnectivity(TrilinearCell({}),
                            std::numeric_limits<double>::quiet_NaN());
    } catch (const std::invalid_argument &) {
      rejected = true;
    }
    require(rejected, "Nonfinite connectivity level was accepted");
    std::cout << "PASS exact local connectivity, critical continua and shared faces\n";
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
}
