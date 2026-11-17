#pragma once

namespace topology {
struct ContourRegion {
  enum class Kind { Outside, Node, Arc };
  Kind kind = Kind::Outside;
  unsigned index = 0; // Index is meaningful only for Node or Arc.
};

} // namespace topology
