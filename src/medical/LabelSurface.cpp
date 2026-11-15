#include "topology/medical/LabelSurface.hpp"
#include <limits>
#include <stdexcept>

namespace topology {
std::vector<LabelSurfaceVertex> labelSurface(glm::ivec3 d,
    const std::vector<uint8_t> &labels, std::size_t maxVertices) {
  std::size_t count = 1;
  for (int axis = 0; axis < 3; ++axis) {
    if (d[axis] <= 0 || count > std::numeric_limits<std::size_t>::max() / d[axis])
      throw std::invalid_argument("Invalid label surface dimensions");
    count *= d[axis];
  }
  if (labels.size() != count)
    throw std::invalid_argument("Label surface dimensions differ from labels");
  const auto index = [d](glm::ivec3 p) {
    return (std::size_t(p.z)*d.y + p.y)*d.x + p.x;
  };
  std::vector<LabelSurfaceVertex> vertices;
  for (int z = 0; z < d.z; ++z)
    for (int y = 0; y < d.y; ++y)
      for (int x = 0; x < d.x; ++x) {
        const glm::ivec3 p(x, y, z);
        const unsigned label = labels[index(p)];
        if (label > 6) throw std::invalid_argument("Unsupported surface label");
        if (!label) continue;
        for (int axis = 0; axis < 3; ++axis)
          for (int sign : {-1, 1}) {
            auto q = p;
            q[axis] += sign;
            if (q[axis] >= 0 && q[axis] < d[axis] && labels[index(q)] == label)
              continue;
            if (vertices.size() > maxVertices || maxVertices - vertices.size() < 6)
              throw std::length_error("Label surface exceeds vertex budget; use a smaller ROI");
            glm::vec3 center(p), u(0), v(0);
            center[axis] += .5f * sign;
            u[(axis + 1) % 3] = .5f;
            v[(axis + 2) % 3] = .5f * sign;
            const glm::vec3 corners[]{center-u-v, center+u-v, center+u+v, center-u+v};
            for (int corner : {0, 1, 2, 0, 2, 3})
              vertices.push_back({corners[corner], label});
          }
      }
  return vertices;
}
} // namespace topology
