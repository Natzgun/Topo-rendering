#pragma once
#include "topology/medical/Volume.hpp"
#include <array>
#include <cstddef>
#include <optional>

namespace topology {
// Unit hexahedron; corner index is x + 2*y + 4*z. No tetrahedral subdivision.
class TrilinearCell {
public:
  explicit TrilinearCell(std::array<double, 8> values);
  double value(glm::dvec3 p) const;
  glm::dvec3 gradient(glm::dvec3 p) const; // Derivatives in cell coordinates.
  struct Bracket {
    glm::ivec3 low, high;
  };
  // Weber et al., Section V, Algorithm 1: axis-parallel monotone paths through p.
  // These endpoints alone do not determine topology; a cell may contain saddles.
  Bracket bracket(glm::dvec3 p) const;

private:
  std::array<double, 8> values_;
};

// Read-only, zero-copy view of the complete CT. Source must outlive this view
// and remain unchanged. Labels never restrict the scalar domain.
class TrilinearField {
public:
  explicit TrilinearField(const MedicalVolume &volume);
  TrilinearField(const MedicalVolume &&) = delete;
  glm::ivec3 dimensions() const { return volume_.dimensions; }
  std::size_t vertexIndex(glm::ivec3 p) const; // Original CT linear index.
  TrilinearCell cell(glm::ivec3 lower) const;
  // Sample-center coordinates: domain [0,nx-1] x [0,ny-1] x [0,nz-1].
  // Outside/nonfinite positions return nullopt; no padding or extrapolation.
  std::optional<double> sample(glm::dvec3 p) const;

private:
  const MedicalVolume &volume_;
};
} // namespace topology
