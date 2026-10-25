#pragma once

#include <glm/glm.hpp>
#include <array>
#include <memory>
#include <vector>

namespace topology {

enum class Shape {
  VerticalTorus,
  Sphere,
  HorizontalTorus,
  BranchedTorus,
  TwinPeaks
};

struct Vertex {
  glm::vec3 position;
  glm::vec3 normal;
};

struct SurfaceMesh {
  std::vector<Vertex> vertices;
  std::vector<std::array<unsigned, 3>> triangles;
  float minHeight = 0.0f;
  float maxHeight = 0.0f;
  std::vector<std::vector<unsigned>> adjacency() const;
};

// A surface owns its mathematical definition, not its OpenGL resources.
class Surface {
public:
  virtual ~Surface() = default;
  virtual SurfaceMesh triangulate(unsigned resolution = 128) const = 0;
  virtual const char *name() const = 0;
};

class TorusSurface final : public Surface {
public:
  static constexpr float majorRadius = 1.25f;
  static constexpr float minorRadius = 0.48f;
  explicit TorusSurface(bool horizontal = false) : horizontal_(horizontal) {}
  SurfaceMesh triangulate(unsigned resolution) const override;
  const char *name() const override;

private:
  bool horizontal_;
};

class SphereSurface final : public Surface {
public:
  static constexpr float radius = 1.60f;
  SurfaceMesh triangulate(unsigned resolution) const override;
  const char *name() const override { return "Sphere"; }
};

// A genus-one surface whose height function has three upper peaks.
// The handle remains a torus; the extra Reeb branches come from the height
// landscape.
class BranchedTorusSurface final : public Surface {
public:
  SurfaceMesh triangulate(unsigned resolution) const override;
  const char *name() const override { return "Branched torus"; }
};

std::unique_ptr<Surface> makeSurface(Shape shape);

// The invertible shear y' = y + a*x*x preserves the sphere's genus zero.
class TwinPeaksSurface final : public Surface {
public:
  static constexpr float shear = 0.65f;
  SurfaceMesh triangulate(unsigned resolution) const override;
  const char *name() const override { return "Twin peaks (no handle)"; }
};

} // namespace topology
