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
} // namespace
int main() {
  try {
    faceTests();
    sharedFaceTests();
    std::cout << "PASS trilinear face saddles and shared grid face identity\n";
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
}
