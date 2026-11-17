#include "topology/medical/TrilinearNodeLocation.hpp"
#include "topology/medical/TrilinearCriticalPoints.hpp"
#include "TrilinearCellKernel.hpp"
#include "TrilinearImplicitGraph.hpp"
#include "TrilinearExact.hpp"
#include <algorithm>
#include <cmath>
#include <map>

namespace topology {
std::vector<TrilinearNodeLocation> trilinearNodeLocations(
    const TrilinearContourTree &tree, const std::vector<unsigned> &nodes,
    const TrilinearBuildOptions &options) {
  if (!tree.nativeSource)
    throw std::invalid_argument("Physical provenance requires a production tree");
  const auto &source = *tree.nativeSource;
  const TrilinearField field(source);
  const auto d = source.dimensions;
  std::vector<TrilinearNodeLocation> result(nodes.size());
  std::map<std::size_t, std::vector<std::size_t>> pending;
  for (std::size_t i = 0; i < nodes.size(); ++i) {
    options.checkpoint(TrilinearBuildStage::Cells, i, nodes.size());
    const auto &node = tree.nodes.at(nodes[i]);
    if (node.anchor < source.density.size()) {
      const auto id = node.anchor;
      if (compareTrilinearCriticalValues(node.value, {detail::binary(source.density[id]), 0, 0}))
        throw std::invalid_argument("Native anchor no longer matches the original field");
      result[i] = {TrilinearLocationKind::NativeVertex,
          {double(id % d.x), double((id / d.x) % d.y), double(id / (std::size_t(d.x)*d.y))}, {}};
    } else {
      result[i].reason = "Anchor absent from replayed production graph";
      pending[node.anchor].push_back(i);
    }
  }
  if (pending.empty()) return result;
  detail::trilinearImplicitGraph(source, options,
      [&](auto id, const auto &value, glm::ivec3 low, int face, const auto *kernel) {
    const auto request = pending.find(id);
    if (request == pending.end()) return;
    for (const auto i : request->second) {
      const auto &expected = tree.nodes[nodes[i]].value;
      if (compareTrilinearCriticalValues(value, expected))
        throw std::invalid_argument("Event anchor no longer matches the original field");
    }
    TrilinearNodeLocation location;
    const auto cell = field.cell(low);
    if (face >= 0) {
      const auto saddle = trilinearFaceSaddle(cell, face / 2, face % 2);
      if (saddle.status == CriticalPointStatus::Resolved && saddle.saddle)
        location = {TrilinearLocationKind::FaceSaddle,
                    glm::dvec3(low) + saddle.saddle->position, {}};
      else location.reason = "Face position is numerically unresolved";
    } else {
      // Distinct quotient components can cross one critical height. Matching
      // their heights alone would attach a saddle to the wrong spatial contour.
      const auto aliases = std::count_if(kernel->values.begin(), kernel->values.end(),
          [&](const auto &v) { return compareTrilinearCriticalValues(v, value) == 0; });
      const auto exact = trilinearBodyStationaryValues(cell);
      const auto numeric = trilinearBodySaddles(cell);
      if (aliases != 1)
        location.reason = "Multiple local quotient components at the event height";
      else if (numeric.status != CriticalPointStatus::Resolved || exact.size() != numeric.saddles.size())
        location.reason = "Non-isolated or numerically unresolved body stationary set";
      else {
        location.reason = "Local quotient widget is not an isolated body saddle";
        for (std::size_t j = 0; j < exact.size(); ++j)
          if (!exact[j].continuum && compareTrilinearCriticalValues(exact[j].value, value) == 0) {
            // Ordering comes from EXACT stationary values; binary64 is used
            // only for geometry after association, never for topology.
            const auto &s = numeric.saddles[j];
            const double v = value.a.template convert_to<double>() +
                value.b.template convert_to<double>()*std::sqrt(value.d.template convert_to<double>());
            if (std::abs(s.value - v) <= 1e-10*std::max(1., std::abs(v)))
              location = {TrilinearLocationKind::BodySaddle, glm::dvec3(low) + s.position, {}};
            else location.reason = "Numerical body position fails its associated scalar residual";
          }
      }
    }
    for (const auto i : request->second) result[i] = location;
  });
  return result;
}
} // namespace topology
