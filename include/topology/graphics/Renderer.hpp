#pragma once
#include "topology/graphics/Buffer.hpp"
#include "topology/graphics/Shader.hpp"
#include "topology/topology/Graph.hpp"
#include "topology/topology/GraphLayout.hpp"
#include "topology/topology/LevelSet.hpp"
#include <cstdint>
#include <functional>

namespace topology {

struct Viewport {
  int x, y, width, height;
};
struct Camera {
  float yaw = 0.30f;
  float pitch = 0.23f;
  float distance = 6.4f;
  glm::mat4 matrix(float aspect) const;
};

glm::vec3 heightColor(float normalizedHeight);

class Renderer {
public:
  Renderer();
  void setSurface(const SurfaceMesh &mesh,
                  const std::vector<unsigned> *highlighted = nullptr);
  void drawSurface(Viewport viewport, const Camera &camera,
                   const LevelSet &level, float height, bool plane,
                   bool wireframe, bool dimFuture);
  void drawGraph(Viewport viewport, const Graph &graph, float minHeight,
                 float maxHeight, float height, bool progressive, int selected,
                 bool mapper, const GraphView2D &view = {},
                 const std::vector<uint8_t> &highlightedNodes = {},
                 const std::vector<uint8_t> &highlightedEdges = {},
                 const std::function<glm::vec4(unsigned, float)> &edgeMaterial = {},
                 bool showSweep = true, const std::vector<float> &edgeWidths = {},
                 const std::vector<uint8_t> &contextEdges = {},
                 // User-assigned branch colours (alpha 0 = none), drawn over the height colour.
                 const std::vector<glm::vec4> &edgeColors = {},
                 const std::vector<glm::vec4> &nodeColors = {});
  static glm::vec2 graphPosition(glm::vec2 pixel, glm::vec2 size, float minimum,
                                 float maximum);

private:
  void begin(Viewport viewport, const glm::mat4 &matrix);
  void draw(const std::vector<RenderVertex> &vertices, GLenum primitive);
  void drawGraphBatch(std::vector<RenderVertex> &vertices, GLenum primitive, bool finish = false);
  Shader shader_;
  Shader graphNodeShader_;
  Buffer surface_;
  Buffer dynamic_;
};

} // namespace topology
