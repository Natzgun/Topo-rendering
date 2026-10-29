#include "topology/medical/TrilinearContourTree.hpp"
#include "TrilinearExact.hpp"
#include <cmath>

namespace topology {
TrilinearReferenceSample trilinearProductionSample(const TrilinearContourTree &tree,
    glm::dvec3 position) {
  using detail::Rational;
  if (!tree.nativeSource || tree.lookupParent.size() != tree.nodes.size())
    throw std::invalid_argument("Production lookup requires an indexed native trilinear tree");
  const auto &source = *tree.nativeSource;
  const auto d = source.dimensions;
  glm::ivec3 low;
  std::array<Rational, 3> p;
  for (int axis = 0; axis < 3; ++axis) {
    if (!std::isfinite(position[axis]) || position[axis] < 0 || position[axis] > d[axis] - 1) return {};
    low[axis] = std::min(int(std::floor(position[axis])), d[axis] - 2);
    p[axis] = detail::binary(position[axis]) - low[axis];
  }
  std::array<Rational, 8> corners;
  const auto nativeId = [&](unsigned corner) {
    const auto q = low + glm::ivec3(corner & 1, (corner >> 1) & 1, (corner >> 2) & 1);
    return (std::size_t(q.z)*d.y + q.y)*d.x + q.x;
  };
  for (unsigned i = 0; i < 8; ++i) corners[i] = detail::binary(source.density[nativeId(i)]);
  const auto evaluate = [&](const std::array<Rational, 3> &q) {
    Rational value = 0;
    for (unsigned i = 0; i < 8; ++i) {
      Rational weight = 1;
      for (int axis = 0; axis < 3; ++axis)
        weight *= (i & (1 << axis)) ? q[axis] : Rational(1 - q[axis]);
      value += weight*corners[i];
    }
    return value;
  };
  const Rational value = evaluate(p);
  // Algorithm 1 with exact tensor values: no rounded derivative or perturbed
  // critical height can reverse an endpoint decision.
  auto descending = p, ascending = p;
  descending[0] = 0; ascending[0] = 1;
  if (evaluate(descending) > evaluate(ascending)) std::swap(descending, ascending);
  for (int axis = 1; axis < 3; ++axis) {
    auto other = descending;
    descending[axis] = 0; other[axis] = 1;
    if (evaluate(descending) > evaluate(other)) descending = other;
    other = ascending;
    ascending[axis] = 0; other[axis] = 1;
    if (evaluate(ascending) < evaluate(other)) ascending = other;
  }
  const auto region = [&](const auto &q) {
    unsigned corner = 0;
    for (int axis = 0; axis < 3; ++axis) if (q[axis] == 1) corner |= 1u << axis;
    return tree.vertexRegions.at(nativeId(corner));
  };
  const auto lower = region(descending), upper = region(ascending);
  if (lower.kind == ContourRegion::Kind::Outside || upper.kind == ContourRegion::Kind::Outside)
    throw std::logic_error("Monotone endpoint has no native contour region");
  unsigned a = lower.kind == ContourRegion::Kind::Node ? lower.index : tree.arcs[lower.index].from;
  unsigned b = upper.kind == ContourRegion::Kind::Node ? upper.index : tree.arcs[upper.index].to;
  const TrilinearCriticalValue height{value, 0, 0};
  const auto nodeMatch = [&](unsigned node) {
    return compareTrilinearCriticalValues(tree.nodes[node].value, height) == 0;
  };
  const auto arcMatch = [&](unsigned arc) {
    const auto &edge = tree.arcs[arc];
    return compareTrilinearCriticalValues(tree.nodes[edge.from].value, height) < 0 &&
           compareTrilinearCriticalValues(height, tree.nodes[edge.to].value) < 0;
  };
  while (a != b) {
    auto &node = tree.lookupDepth[a] >= tree.lookupDepth[b] ? a : b;
    if (nodeMatch(node)) return {{ContourRegion::Kind::Node, node}, value};
    const unsigned arc = tree.lookupParentArc[node];
    if (arcMatch(arc)) return {{ContourRegion::Kind::Arc, arc}, value};
    node = tree.lookupParent[node];
  }
  if (nodeMatch(a)) return {{ContourRegion::Kind::Node, a}, value};
  throw std::logic_error("Exact monotone path did not identify a contour region");
}
} // namespace topology
