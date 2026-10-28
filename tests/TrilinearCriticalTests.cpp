#include "topology/medical/TrilinearCriticalPoints.hpp"
#include <cmath>
#include <iostream>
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
void faceTests() {
  for (int axis = 0; axis < 3; ++axis)
    for (int side = 0; side < 2; ++side) {
      const int u = (axis + 1) % 3, v = (axis + 2) % 3;
      const auto cell = analytic([&](glm::dvec3 p) {
        return 100 + 8*(p[u] - .25)*(p[v] - .75) + 3*p[axis];
      });
      const auto face = trilinearFaceSaddle(cell, axis, side);
      require(face.status == CriticalPointStatus::Resolved && face.saddle,
              "Missing bilinear saddle on a cube face");
      const auto &s = *face.saddle;
      require(s.position[axis] == side && s.position[u] == .25 &&
                  s.position[v] == .75 && s.value == 100 + 3*side,
              "Incorrect face saddle position/value");
      const auto g = cell.gradient(s.position);
      require(std::abs(g[u]) < 1e-12 && std::abs(g[v]) < 1e-12,
              "Face tangent gradient is nonzero at saddle");
      const auto affine = analytic([](glm::dvec3 p) { return p.x + 2*p.y; });
      require(!trilinearFaceSaddle(affine, axis, side).saddle,
              "Affine face invented an interior saddle");
    }
  const auto outside = analytic([](glm::dvec3 p) {
    return (p.x - 2)*(p.y - .5);
  });
  require(!trilinearFaceSaddle(outside, 2, 0).saddle,
          "Face saddle outside the cell was retained");
  const auto close = analytic([](glm::dvec3 p) {
    return (p.x - 1e-14)*(p.y - .5);
  });
  require(trilinearFaceSaddle(close, 2, 0).status ==
              CriticalPointStatus::Uncertain,
          "Near-edge predicate must not silently snap a saddle");
  const auto constant = analytic([](glm::dvec3) { return 9.; });
  require(!trilinearFaceSaddle(constant, 2, 1).saddle,
          "Constant face invented an isolated saddle");
}
void sharedFaceTests() {
  for (int axis = 0; axis < 3; ++axis) {
    glm::ivec3 lower(3, 5, 7), next = lower;
    ++next[axis];
    require(trilinearFaceKey(lower, axis, 1) ==
                trilinearFaceKey(next, axis, 0),
            "Adjacent cells disagree on shared face identity");
    const int u = (axis + 1) % 3, v = (axis + 2) % 3;
    const auto left = analytic([&](glm::dvec3 p) {
      return (p[u] - .25)*(p[v] - .75) + (p[axis] - 1)*17;
    });
    const auto right = analytic([&](glm::dvec3 p) {
      return (p[u] - .25)*(p[v] - .75) + p[axis]*31;
    });
    const auto a = *trilinearFaceSaddle(left, axis, 1).saddle;
    const auto b = *trilinearFaceSaddle(right, axis, 0).saddle;
    require(a.value == b.value &&
                glm::dvec3(lower) + a.position == glm::dvec3(next) + b.position,
            "Off-face samples changed a shared-face event");
  }
}
void bodyTests() {
  const auto check = [](const TrilinearCell &cell, unsigned count) {
    const auto result = trilinearBodySaddles(cell);
    if (result.status != CriticalPointStatus::Resolved || result.saddles.size() != count)
      std::cerr << "Body expected " << count << ", got " << result.saddles.size()
                << ", status " << static_cast<int>(result.status) << '\n';
    require(result.status == CriticalPointStatus::Resolved &&
                result.saddles.size() == count,
            "Incorrect number of isolated body saddles");
    for (const auto &s : result.saddles)
      require(glm::length(cell.gradient(s.position)) < 1e-8 &&
                  s.value == cell.value(s.position),
              "Body candidate does not satisfy original gradient/value");
    return result;
  };
  const auto affine = analytic([](glm::dvec3 p) { return 1 + p.x - 2*p.y; });
  check(affine, 0);
  const auto constant = analytic([](glm::dvec3) { return 3.; });
  check(constant, 0);
  const auto single = analytic([](glm::dvec3 p) {
    return p.x*p.y + p.x*p.z + p.y*p.z - p.x - p.y - p.z;
  });
  const auto one = check(single, 1).saddles.front();
  require(glm::length(one.position - glm::dvec3(.5)) < 1e-12 &&
              std::abs(one.value + .75) < 1e-12 && one.index == 2,
          "Quadratic trilinear saddle has wrong position/index");
  // Cubic has two stationary points at centered coordinates +/-sqrt(.04).
  // Exercise all axis permutations and a coordinate reflection.
  for (int axis = 0; axis < 3; ++axis)
    for (int reflected = 0; reflected < 2; ++reflected) {
      const auto cubic = analytic([&](glm::dvec3 p) {
        if (reflected)
          p[axis] = 1 - p[axis];
        p -= .5;
        return 17 + p.x*p.y*p.z - .04*(p.x + p.y + p.z);
      });
      const auto pair = check(cubic, 2);
      for (const auto &s : pair.saddles) {
        auto p = s.position;
        if (reflected)
          p[axis] = 1 - p[axis];
        const double expected = s.index == 2 ? .7 : .3;
        require(glm::length(p - glm::dvec3(expected)) < 1e-10 &&
                    std::abs(s.value - (s.index == 2 ? 16.984 : 17.016)) < 1e-10,
                "Cubic body saddle location/value/index changed under reflection");
      }
    }
  // Distinct coordinates expose a fixed-axis elimination error.
  for (auto center : {glm::dvec3(.2, .4, .7), glm::dvec3(.7, .2, .4),
                      glm::dvec3(.4, .7, .2)}) {
    const auto shifted = analytic([&](glm::dvec3 p) {
      p -= center;
      return p.x*p.y + 2*p.x*p.z + 3*p.y*p.z;
    });
    require(glm::length(check(shifted, 1).saddles[0].position - center) < 1e-12,
            "Elimination chart changed the physical saddle position");
  }
  for (double scale : {1e-9, 1., 1e9}) {
    const auto scaled = analytic([&](glm::dvec3 p) {
      p -= .5;
      return -scale*(p.x*p.y + p.x*p.z + p.y*p.z);
    });
    const auto result = trilinearBodySaddles(scaled);
    require(result.status == CriticalPointStatus::Resolved &&
                result.saddles.size() == 1 && result.saddles[0].index == 1,
            "Scalar scale/sign changed body detection or Hessian index");
  }
  const auto line = analytic([](glm::dvec3 p) {
    return (p.x - .5)*(p.y - .5);
  });
  require(trilinearBodySaddles(line).status == CriticalPointStatus::Degenerate,
          "Stationary line must not become one arbitrary body saddle");
  const auto crossing = analytic([](glm::dvec3 p) {
    return (p.x - .5)*(p.y - .5)*(p.z - .5);
  });
  require(trilinearBodySaddles(crossing).status != CriticalPointStatus::Resolved,
          "Intersecting critical lines must not be silently treated as regular");
}
} // namespace
int main() {
  try {
    faceTests();
    sharedFaceTests();
    bodyTests();
    std::cout << "PASS trilinear face/body events and shared face identity\n";
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
}
