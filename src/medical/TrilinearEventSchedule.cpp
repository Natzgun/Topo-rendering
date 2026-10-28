#include "topology/medical/TrilinearEventSchedule.hpp"
#include "TrilinearExact.hpp"
#include <algorithm>
#include <tuple>

namespace topology {
TrilinearEventSchedule trilinearEventSchedule(const TrilinearField &field,
    std::size_t maxOccurrences) {
  using namespace detail;
  using Kind = TrilinearEventOccurrence::Kind;
  const auto dims = field.dimensions();
  const auto vertices = field.vertexIndex(dims - 1) + 1;
  if (vertices > maxOccurrences)
    throw std::length_error("Trilinear event occurrences exceed count budget");
  TrilinearEventSchedule result;
  auto &events = result.occurrences;
  events.reserve(vertices);
  const auto append = [&](const ExactRoot &value, Kind kind, glm::ivec3 lower,
                           int axis, bool continuum) {
    if (events.size() >= maxOccurrences)
      throw std::length_error("Trilinear event occurrences exceed count budget");
    events.push_back({value, kind, lower, axis, continuum});
  };
  for (int z = 0; z < dims.z; ++z)
    for (int y = 0; y < dims.y; ++y)
      for (int x = 0; x < dims.x; ++x) {
        const glm::ivec3 p(x, y, z);
        append({binary(*field.sample(glm::dvec3(p))), 0, 0}, Kind::Vertex, p, -1, false);
      }
  // Enumerate each native face exactly once, including both box boundaries.
  for (int axis = 0; axis < 3; ++axis) {
    const int u = (axis + 1) % 3, v = (axis + 2) % 3;
    auto extents = dims - 1;
    ++extents[axis];
    for (int z = 0; z < extents.z; ++z)
      for (int y = 0; y < extents.y; ++y)
        for (int x = 0; x < extents.x; ++x) {
          const glm::ivec3 low(x, y, z);
          std::array<Rational, 4> values;
          for (int i = 0; i < 4; ++i) {
            auto p = low;
            p[u] += i & 1;
            p[v] += i >> 1;
            values[i] = binary(*field.sample(glm::dvec3(p)));
          }
          const Rational b = values[1] - values[0], c = values[2] - values[0];
          const Rational d = values[3] - values[2] - values[1] + values[0];
          if (d == 0) {
            if (b == 0 && c == 0)
              append({values[0], 0, 0}, Kind::FaceStationary, low, axis, true);
          } else {
            const Rational s = -c/d, t = -b/d;
            if (s > 0 && s < 1 && t > 0 && t < 1)
              append({Rational(values[0] - b*c/d), 0, 0}, Kind::FaceStationary,
                      low, axis, false);
          }
        }
  }
  for (int z = 0; z < dims.z - 1; ++z)
    for (int y = 0; y < dims.y - 1; ++y)
      for (int x = 0; x < dims.x - 1; ++x) {
        const glm::ivec3 low(x, y, z);
        for (const auto &event : trilinearBodyStationaryValues(field.cell(low)))
          append(event.value, Kind::BodyStationary, low, -1, event.continuum);
      }
  std::sort(events.begin(), events.end(), [](const auto &a, const auto &b) {
    const int order = compare(a.value, b.value);
    if (order != 0)
      return order < 0;
    // Stable provenance order only; these keys do not perturb the scalar value.
    return std::tie(a.kind, a.lower.z, a.lower.y, a.lower.x, a.axis) <
           std::tie(b.kind, b.lower.z, b.lower.y, b.lower.x, b.axis);
  });
  result.offsets.push_back(0);
  for (std::size_t i = 1; i < events.size(); ++i)
    if (compare(events[i - 1].value, events[i].value) != 0)
      result.offsets.push_back(i);
  result.offsets.push_back(events.size());
  return result;
}
} // namespace topology
