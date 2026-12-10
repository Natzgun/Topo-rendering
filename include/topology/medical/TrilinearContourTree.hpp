#pragma once
#include "topology/medical/TrilinearEventSchedule.hpp"
#include "topology/medical/TrilinearLevelComponents.hpp"
#include "topology/medical/ContourRegion.hpp"
#include "topology/medical/TrilinearBuild.hpp"

namespace topology {
struct TrilinearTreeLimits {
  std::size_t maxOccurrences = 100000, maxNodes = 100000;
  std::size_t maxCellVisits = 1000000, maxEdgeTableBytes = 64u*1024u*1024u;
};
// Augmented contour tree: regular event-height crossings are intentionally
// retained. Node heights are exact; scalar ranks must never replace HU values.
struct TrilinearContourComplex {
  struct Node { TrilinearCriticalValue value; std::size_t batch, anchor; };
  struct Arc { unsigned from, to; std::size_t cut, anchor; };
  glm::ivec3 dimensions{0};
  std::vector<Node> nodes;
  std::vector<Arc> arcs;
  std::vector<unsigned> vertexNodes; // Native CT linear indices, no organ crop.
  std::vector<TrilinearCriticalValue> heights;
  std::vector<TrilinearRational> cuts; // Rational regular cuts, plus box extrema.
};
// Reference construction: bands each contain exactly one candidate height;
// isosurface components on intervening cuts provide their complete incidence.
// Explicit visit/count/table budgets, no sampled-level or diagnostic fallback.
TrilinearContourComplex trilinearContourComplex(const TrilinearField &field,
    const TrilinearTreeLimits &limits = {});
struct TrilinearContourTree {
  struct Arc { unsigned from, to; };
  TrilinearContourComplex complex; // Retained reference incidence/correspondence.
  std::vector<TrilinearContourComplex::Node> nodes;
  std::vector<Arc> arcs;
  std::vector<int> joinParent, splitParent; // Augmented-node IDs, exact height order.
  std::vector<ContourRegion> vertexRegions, complexNodeRegions, complexArcRegions;
  TrilinearTreeLimits limits;
  // Production construction borrows the immutable original CT. Its augmented
  // reference bands and per-native exact-value copies are intentionally absent.
  const MedicalVolume *nativeSource = nullptr;
  std::vector<unsigned> lookupParent, lookupDepth, lookupParentArc;
  std::vector<unsigned> lookupJump; // Skew-binary ancestor jumps: O(log n) lookups.
};
// Independently sweep/combine augmented join/split trees and require agreement
// with band incidence, then suppress regular nodes while retaining ownership.
TrilinearContourTree trilinearContourTree(const TrilinearField &field,
    const TrilinearTreeLimits &limits = {});
TrilinearContourTree trilinearProductionTree(const MedicalVolume &source,
    const TrilinearBuildOptions &options = {});
struct TrilinearReferenceSample {
  ContourRegion region;
  TrilinearRational value = 0;
};
// Production lookup follows exact Algorithm 1 endpoints through the reduced
// tree. It never recomputes a global level or band component table.
TrilinearReferenceSample trilinearProductionSample(const TrilinearContourTree &tree,
    glm::dvec3 position);
// Exact binary64 index-position query. Source must be the unchanged field used
// to build tree. This CPU reference recomputes a global band, NOT a ray marcher.
TrilinearReferenceSample trilinearTreeSample(const TrilinearContourTree &tree,
    const TrilinearField &field, glm::dvec3 position);
} // namespace topology
