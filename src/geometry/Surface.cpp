#include "topology/geometry/Surface.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace topology {
namespace {
constexpr float pi = 3.14159265358979323846f;

void measureHeights(SurfaceMesh &mesh) {
  mesh.minHeight = mesh.maxHeight = mesh.vertices.front().position.y;
  for (const auto &vertex : mesh.vertices) {
    mesh.minHeight = std::min(mesh.minHeight, vertex.position.y);
    mesh.maxHeight = std::max(mesh.maxHeight, vertex.position.y);
  }
}
} // namespace

std::vector<std::vector<unsigned>> SurfaceMesh::adjacency() const {
  std::vector<std::vector<unsigned>> neighbors(vertices.size());
  for (const auto &triangle : triangles) {
    for (unsigned i = 0; i < 3; ++i) {
      const unsigned a = triangle[i], b = triangle[(i + 1) % 3];
      neighbors[a].push_back(b);
      neighbors[b].push_back(a);
    }
  }
  for (auto &list : neighbors) {
    std::sort(list.begin(), list.end());
    list.erase(std::unique(list.begin(), list.end()), list.end());
  }
  return neighbors;
}

SurfaceMesh TorusSurface::triangulate(unsigned resolution) const {
  if (resolution < 8 || resolution % 4 != 0)
    throw std::invalid_argument(
        "Torus resolution must be a multiple of four, at least eight");
  SurfaceMesh mesh;
  const unsigned tubeResolution = resolution;
  for (unsigned i = 0; i < resolution; ++i) {
    const float u = 2.0f * pi * i / resolution;
    for (unsigned j = 0; j < tubeResolution; ++j) {
      const float v = 2.0f * pi * j / tubeResolution;
      const float radius = majorRadius + minorRadius * std::cos(v);
      glm::vec3 point(radius * std::cos(u), radius * std::sin(u),
                      minorRadius * std::sin(v));
      glm::vec3 normal(std::cos(v) * std::cos(u), std::cos(v) * std::sin(u),
                       std::sin(v));
      if (horizontal_) {
        point = {point.x, point.z, -point.y};
        normal = {normal.x, normal.z, -normal.y};
      }
      mesh.vertices.push_back({point, normal});
    }
  }
  // Wrap indices instead of duplicating the seam: topology needs welded
  // vertices.
  const auto index = [=](unsigned i, unsigned j) {
    return (i % resolution) * tubeResolution + j % tubeResolution;
  };
  for (unsigned i = 0; i < resolution; ++i) {
    for (unsigned j = 0; j < tubeResolution; ++j) {
      const unsigned a = index(i, j), b = index(i + 1, j);
      const unsigned c = index(i + 1, j + 1), d = index(i, j + 1);
      mesh.triangles.push_back({a, b, c});
      mesh.triangles.push_back({a, c, d});
    }
  }
  measureHeights(mesh);
  return mesh;
}

const char *TorusSurface::name() const {
  return horizontal_ ? "Horizontal torus" : "Vertical torus";
}

SurfaceMesh SphereSurface::triangulate(unsigned resolution) const {
  if (resolution < 8 || resolution % 4 != 0)
    throw std::invalid_argument(
        "Sphere resolution must be a multiple of four, at least eight");
  SurfaceMesh mesh;
  const unsigned rings = resolution / 2;
  mesh.vertices.push_back({{0, radius, 0}, {0, 1, 0}});
  for (unsigned i = 1; i < rings; ++i) {
    const float latitude = pi * i / rings;
    for (unsigned j = 0; j < resolution; ++j) {
      const float longitude = 2.0f * pi * j / resolution;
      const glm::vec3 normal(std::sin(latitude) * std::cos(longitude),
                             std::cos(latitude),
                             std::sin(latitude) * std::sin(longitude));
      mesh.vertices.push_back({radius * normal, normal});
    }
  }
  const unsigned south = static_cast<unsigned>(mesh.vertices.size());
  mesh.vertices.push_back({{0, -radius, 0}, {0, -1, 0}});
  const auto index = [=](unsigned ring, unsigned j) {
    return 1 + (ring - 1) * resolution + j % resolution;
  };
  for (unsigned j = 0; j < resolution; ++j) {
    mesh.triangles.push_back({0, index(1, j + 1), index(1, j)});
    mesh.triangles.push_back(
        {south, index(rings - 1, j), index(rings - 1, j + 1)});
    for (unsigned i = 1; i + 1 < rings; ++i) {
      const unsigned a = index(i, j), b = index(i, j + 1);
      const unsigned c = index(i + 1, j + 1), d = index(i + 1, j);
      mesh.triangles.push_back({a, b, c});
      mesh.triangles.push_back({a, c, d});
    }
  }
  measureHeights(mesh);
  return mesh;
}

SurfaceMesh BranchedTorusSurface::triangulate(unsigned resolution) const {
  // Start from the welded torus: no new handles or disconnected pieces.
  // Localized vertical lifts create two high peaks and a shorter side peak.
  auto mesh = TorusSurface{}.triangulate(resolution);
  const auto wrappedDistance = [](float angle) {
    return std::atan2(std::sin(angle), std::cos(angle));
  };
  const auto lift = [&](float u, float v, float centerU, float centerV,
                        float widthU, float widthV, float amplitude) {
    const float du = wrappedDistance(u - centerU) / widthU;
    const float dv = wrappedDistance(v - centerV) / widthV;
    return amplitude * std::exp(-0.5f * (du * du + dv * dv));
  };
  const auto index = [=](unsigned i, unsigned j) {
    return (i % resolution) * resolution + j % resolution;
  };
  for (unsigned i = 0; i < resolution; ++i) {
    const float u = 2 * pi * i / resolution;
    for (unsigned j = 0; j < resolution; ++j) {
      const float v = 2 * pi * j / resolution;
      mesh.vertices[index(i, j)].position.y +=
          lift(u, v, 1.58f, 1.20f, 0.48f, 0.48f, 0.60f) +
          lift(u, v, 1.58f, -1.20f, 0.48f, 0.48f, 0.73f) +
          lift(u, v, 0.50f, 0.00f, 0.22f, 0.40f, 1.05f);
    }
  }
  // Finite differences on the periodic parameterization keep lighting correct.
  for (unsigned i = 0; i < resolution; ++i) {
    for (unsigned j = 0; j < resolution; ++j) {
      const glm::vec3 du = mesh.vertices[index(i + 1, j)].position -
                           mesh.vertices[index(i + resolution - 1, j)].position;
      const glm::vec3 dv = mesh.vertices[index(i, j + 1)].position -
                           mesh.vertices[index(i, j + resolution - 1)].position;
      mesh.vertices[index(i, j)].normal = glm::normalize(glm::cross(du, dv));
    }
  }
  measureHeights(mesh);
  return mesh;
}

std::unique_ptr<Surface> makeSurface(Shape shape) {
  switch (shape) {
  case Shape::VerticalTorus:
    return std::make_unique<TorusSurface>();
  case Shape::Sphere:
    return std::make_unique<SphereSurface>();
  case Shape::HorizontalTorus:
    return std::make_unique<TorusSurface>(true);
  case Shape::BranchedTorus:
    return std::make_unique<BranchedTorusSurface>();
  case Shape::TwinPeaks:
    return std::make_unique<TwinPeaksSurface>();
  }
  throw std::invalid_argument("Unknown surface");
}

SurfaceMesh TwinPeaksSurface::triangulate(unsigned resolution) const {
  auto mesh = SphereSurface{}.triangulate(resolution);
  for (auto &vertex : mesh.vertices) {
    const float derivative = 2 * shear * vertex.position.x;
    vertex.position.y += shear * vertex.position.x * vertex.position.x;
    // Inverse-transpose Jacobian of the shear.
    vertex.normal =
        glm::normalize(glm::vec3(vertex.normal.x - derivative * vertex.normal.y,
                                 vertex.normal.y, vertex.normal.z));
  }
  measureHeights(mesh);
  return mesh;
}
} // namespace topology
