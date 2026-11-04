#include "topology/graphics/Renderer.hpp"
#include <glm/gtc/matrix_transform.hpp>
#include <algorithm>
#include <cmath>

namespace topology {
namespace {
const glm::vec3 gold(1.0f, 0.76f, 0.30f);
const glm::vec3 muted(0.20f, 0.27f, 0.34f);
const glm::vec3 linked(0.39f, 0.76f, 1.f);
bool marked(const std::vector<uint8_t> &flags, unsigned id) {
  return id < flags.size() && flags[id];
}

RenderVertex vertex(glm::vec3 position, glm::vec3 color) {
  return {position, {0, 0, 1}, color};
}
void line(std::vector<RenderVertex> &vertices, glm::vec3 a, glm::vec3 b,
          glm::vec3 color) {
  vertices.push_back(vertex(a, color));
  vertices.push_back(vertex(b, color));
}

// Screen-space thickness through triangles is portable; wide GL_LINES is not.
void ribbon(std::vector<RenderVertex> &out, glm::vec2 a, glm::vec2 b,
            glm::vec3 color, glm::vec2 worldPerPixel, float pixels) {
  const glm::vec2 screenDelta = (b - a) / worldPerPixel;
  if (glm::length(screenDelta) < 1e-6f)
    return;
  const glm::vec2 n = glm::normalize(glm::vec2(-screenDelta.y, screenDelta.x)) *
                      worldPerPixel * pixels * 0.5f;
  for (auto p : {a - n, b - n, b + n, a - n, b + n, a + n})
    out.push_back(vertex({p.x, p.y, 0}, color));
}

void marker(std::vector<RenderVertex> &out, glm::vec2 center, glm::vec3 color, float radius) {
  // One circular GPU point instead of 72 CPU-generated vertices per marker.
  out.push_back({glm::vec3(center, 0), {radius, 0, 0}, color});
}

void spatialRibbon(std::vector<RenderVertex> &out, glm::vec3 a, glm::vec3 b,
                   glm::vec3 color, const glm::mat4 &matrix,
                   const glm::mat4 &inverse, glm::vec2 size, float pixels) {
  const auto ca = matrix * glm::vec4(a, 1), cb = matrix * glm::vec4(b, 1);
  if (ca.w <= 0 || cb.w <= 0)
    return;
  const auto delta = (glm::vec2(cb) / cb.w - glm::vec2(ca) / ca.w) * size;
  if (glm::length(delta) < 1e-6f)
    return;
  const auto offset =
      glm::normalize(glm::vec2(-delta.y, delta.x)) * pixels / size;
  const auto point = [&](glm::vec4 clip, float side) {
    clip.x += offset.x * clip.w * side;
    clip.y += offset.y * clip.w * side;
    const auto world = inverse * clip;
    return glm::vec3(world) / world.w;
  };
  for (const auto p : {point(ca, -1), point(cb, -1), point(cb, 1),
                       point(ca, -1), point(cb, 1), point(ca, 1)})
    out.push_back(vertex(p, color));
}
} // namespace

glm::vec3 heightColor(float t) {
  t = std::clamp(t, 0.0f, 1.0f);
  const glm::vec3 low(0.24f, 0.40f, 0.94f), middle(0.19f, 0.83f, 0.76f),
      high(0.98f, 0.65f, 0.32f);
  return t < 0.5f ? glm::mix(low, middle, t * 2)
                  : glm::mix(middle, high, (t - 0.5f) * 2);
}

glm::mat4 Camera::matrix(float aspect) const {
  const glm::vec3 eye(distance * std::cos(pitch) * std::sin(yaw),
                      distance * std::sin(pitch),
                      distance * std::cos(pitch) * std::cos(yaw));
  return glm::perspective(glm::radians(43.0f), aspect, 0.1f, 40.0f) *
         glm::lookAt(eye, glm::vec3(0), glm::vec3(0, 1, 0));
}

Renderer::Renderer()
    : shader_(std::string(TOPOLOGY_SHADER_DIR) + "/color.vert",
              std::string(TOPOLOGY_SHADER_DIR) + "/color.frag"),
      graphNodeShader_(std::string(TOPOLOGY_SHADER_DIR) + "/graph_node.vert",
                       std::string(TOPOLOGY_SHADER_DIR) + "/graph_node.frag") {}

void Renderer::setSurface(const SurfaceMesh &mesh,
                          const std::vector<unsigned> *highlighted) {
  std::vector<bool> selected(mesh.vertices.size(), false);
  if (highlighted)
    for (unsigned id : *highlighted)
      selected.at(id) = true;
  std::vector<RenderVertex> vertices;
  for (unsigned i = 0; i < mesh.vertices.size(); ++i) {
    const auto &v = mesh.vertices[i];
    auto color = heightColor((v.position.y - mesh.minHeight) /
                             (mesh.maxHeight - mesh.minHeight));
    if (highlighted)
      color = selected[i] ? gold : color * 0.22f;
    vertices.push_back({v.position, v.normal, color});
  }
  std::vector<unsigned> indices;
  for (const auto &triangle : mesh.triangles)
    indices.insert(indices.end(), triangle.begin(), triangle.end());
  surface_.upload(vertices, indices);
}

void Renderer::begin(Viewport viewport, const glm::mat4 &matrix) {
  glViewport(viewport.x, viewport.y, viewport.width, viewport.height);
  glEnable(GL_SCISSOR_TEST);
  glScissor(viewport.x, viewport.y, viewport.width, viewport.height);
  glClearColor(0.055f, 0.077f, 0.105f, 1);
  glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
  glEnable(GL_BLEND);
  glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
  shader_.use();
  shader_.set("mvp", matrix);
  shader_.set("lit", false);
  shader_.set("dimFuture", false);
  shader_.set("alpha", 1.0f);
}

void Renderer::draw(const std::vector<RenderVertex> &vertices,
                    GLenum primitive) {
  dynamic_.upload(vertices);
  dynamic_.draw(primitive);
}

void Renderer::drawGraphBatch(std::vector<RenderVertex> &vertices, GLenum primitive, bool finish) {
  // Bound transient geometry, not the number of branches available for exploration.
  constexpr std::size_t batchVertices = 16384;
  if (!finish && vertices.size() < batchVertices) return;
  if (!vertices.empty()) draw(vertices, primitive);
  vertices.clear();
}

void Renderer::drawSurface(Viewport viewport, const Camera &camera,
                           const LevelSet &level, float height, bool plane,
                           bool wireframe, bool dimFuture) {
  begin(viewport,
        camera.matrix(static_cast<float>(viewport.width) / viewport.height));
  glEnable(GL_DEPTH_TEST);
  std::vector<RenderVertex> grid;
  for (int i = -5; i <= 5; ++i) {
    const float p = i * 0.5f;
    line(grid, {p, -1.92f, -2.5f}, {p, -1.92f, 2.5f}, muted * 0.60f);
    line(grid, {-2.5f, -1.92f, p}, {2.5f, -1.92f, p}, muted * 0.60f);
  }
  line(grid, {-2.1f, -1.9f, 0}, {-2.1f, 2, 0}, {0.45f, 0.60f, 0.72f});
  draw(grid, GL_LINES);

  shader_.set("lit", true);
  shader_.set("height", height);
  shader_.set("dimFuture", dimFuture);
  glEnable(GL_POLYGON_OFFSET_FILL);
  glPolygonOffset(1.0f, 1.0f);
  surface_.draw(GL_TRIANGLES);
  glDisable(GL_POLYGON_OFFSET_FILL);
  if (wireframe) {
    shader_.set("lit", false);
    shader_.set("alpha", 0.23f);
    glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);
    surface_.draw(GL_TRIANGLES);
    glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);
  }
  shader_.set("lit", false);
  shader_.set("dimFuture", false);
  shader_.set("alpha", 1.0f);
  if (plane) {
    std::vector<RenderVertex> sheet;
    const glm::vec3 a(-1.95f, height, -1.95f), b(1.95f, height, -1.95f);
    const glm::vec3 c(1.95f, height, 1.95f), d(-1.95f, height, 1.95f);
    for (auto p : {a, b, c, a, c, d})
      sheet.push_back(vertex(p, gold));
    glDepthMask(GL_FALSE);
    shader_.set("alpha", 0.11f);
    draw(sheet, GL_TRIANGLES);
    shader_.set("alpha", 0.55f);
    std::vector<RenderVertex> border;
    line(border, a, b, gold);
    line(border, b, c, gold);
    line(border, c, d, gold);
    line(border, d, a, gold);
    draw(border, GL_LINES);
    glDepthMask(GL_TRUE);
  }
  // X-ray contours keep the whole level set visible through the surface.
  glDisable(GL_DEPTH_TEST);
  shader_.set("alpha", 1.0f);
  std::vector<RenderVertex> contour;
  for (const auto &segment : level.segments)
    line(contour, segment.a, segment.b, gold);
  draw(contour, GL_LINES);
  glDisable(GL_SCISSOR_TEST);
}

void Renderer::drawGraph3D(Viewport viewport, const Graph &graph,
                           const std::vector<glm::vec3> &positions,
                           const Camera &camera, float minimum, float maximum,
                           float height, int selected,
                           const std::vector<uint8_t> &highlightedNodes,
                           const std::vector<uint8_t> &highlightedEdges) {
  begin(viewport,
        camera.matrix(static_cast<float>(viewport.width) / viewport.height));
  glEnable(GL_DEPTH_TEST);
  glDisable(GL_CULL_FACE);
  const float range = std::max(0.001f, maximum - minimum);
  std::vector<RenderVertex> lines;
  for (int i = 0; i <= 6; ++i) {
    const float y = -1.5f + i * 0.5f;
    line(lines, {-1.9f, y, -1.9f}, {1.9f, y, -1.9f}, muted * 0.5f);
  }
  line(lines, {-1.9f, -1.5f, -1.9f}, {-1.9f, 1.5f, -1.9f}, muted);
  const float level = 3 * (height - minimum) / range - 1.5f;
  line(lines, {-1.9f, level, -1.9f}, {1.9f, level, -1.9f}, gold);
  draw(lines, GL_LINES);
  std::vector<RenderVertex> paths;
  const auto matrix =
      camera.matrix(static_cast<float>(viewport.width) / viewport.height);
  const auto inverse = glm::inverse(matrix);
  for (unsigned e = 0; e < graph.edges.size(); ++e) {
    const auto &edge = graph.edges[e];
    const bool incident = static_cast<int>(edge.from) == selected ||
                          static_cast<int>(edge.to) == selected;
    spatialRibbon(
        paths, positions.at(edge.from), positions.at(edge.to),
        marked(highlightedEdges, e) ? linked : incident ? gold
                 : heightColor((graph.nodes[edge.from].position.y - minimum) /
                               range) *
                       (selected >= 0 ? 0.35f : 0.8f),
        matrix, inverse, {viewport.width, viewport.height},
        incident ? 3.f : 2.5f);
    drawGraphBatch(paths, GL_TRIANGLES);
  }
  drawGraphBatch(paths, GL_TRIANGLES, true);
  std::vector<RenderVertex> nodes;
  graphNodeShader_.use();
  graphNodeShader_.set("screenSpace", false);
  graphNodeShader_.set("dimFuture", false);
  graphNodeShader_.set("mvp", camera.matrix(static_cast<float>(viewport.width) /
                                            viewport.height));
  graphNodeShader_.set("viewportHeight", static_cast<float>(viewport.height));
  const glm::vec3 towardEye(std::cos(camera.pitch) * std::sin(camera.yaw),
                            std::sin(camera.pitch),
                            std::cos(camera.pitch) * std::cos(camera.yaw));
  const auto right = glm::normalize(glm::cross(glm::vec3(0, 1, 0), towardEye));
  graphNodeShader_.set("towardEye", towardEye);
  graphNodeShader_.set("cameraRight", right);
  graphNodeShader_.set("cameraUp", glm::cross(towardEye, right));
  glEnable(GL_PROGRAM_POINT_SIZE);
  for (unsigned i = 0; i < positions.size(); ++i) {
    const bool active = static_cast<int>(i) == selected;
    const auto color = marked(highlightedNodes, i) ? linked : active ? gold : heightColor((graph.nodes[i].position.y - minimum) / range);
    nodes.push_back({positions[i], {active || marked(highlightedNodes, i) ? 0.085f : 0.055f, 0, 0}, color});
    drawGraphBatch(nodes, GL_POINTS);
  }
  drawGraphBatch(nodes, GL_POINTS, true);
  glDisable(GL_PROGRAM_POINT_SIZE);
  glDisable(GL_SCISSOR_TEST);
}

glm::vec2 Renderer::graphPosition(glm::vec2 pixel, glm::vec2 size,
                                  float minimum, float maximum) {
  return GraphView2D{}.position(pixel, size, minimum, maximum);
}

void Renderer::drawGraph(Viewport viewport, const Graph &graph, float minimum,
                         float maximum, float height, bool progressive,
                         int selected, bool mapper, const GraphView2D &view,
                         const std::vector<uint8_t> &highlightedNodes,
                         const std::vector<uint8_t> &highlightedEdges) {
  const float range = std::max(0.001f, maximum - minimum);
  const auto bounds = view.bounds(minimum, maximum);
  begin(viewport, glm::ortho(bounds.x, bounds.y, bounds.z, bounds.w));
  glDisable(GL_DEPTH_TEST);
  const glm::vec2 scale((bounds.y - bounds.x) / viewport.width,
                        (bounds.w - bounds.z) / viewport.height);
  std::vector<RenderVertex> grid;
  for (int i = 0; i <= 8; ++i) {
    const float y = bounds.z + (bounds.w - bounds.z) * i / 8;
    if (y >= minimum && y <= maximum)
      ribbon(grid, {bounds.x, y}, {bounds.y, y}, muted * 0.50f, scale, 1);
  }
  ribbon(grid, {bounds.x + scale.x, bounds.z}, {bounds.x + scale.x, bounds.w},
         muted, scale, 1);
  draw(grid, GL_TRIANGLES);

  if (mapper) {
    std::vector<RenderVertex> cover;
    int previousInterval = -1;
    for (const auto &node : graph.nodes) {
      if (node.interval == previousInterval)
        continue;
      previousInterval = node.interval;
      const float x = -1.20f + 0.13f * (node.interval % 2);
      ribbon(cover, {x, node.lower}, {x, node.upper},
             heightColor(((node.lower + node.upper) * 0.5f - minimum) / range),
             scale, 7);
      drawGraphBatch(cover, GL_TRIANGLES);
    }
    drawGraphBatch(cover, GL_TRIANGLES, true);
  }

  shader_.set("height", height);
  shader_.set("dimFuture", progressive);
  std::vector<RenderVertex> paths;
  for (unsigned e = 0; e < graph.edges.size(); ++e) {
    const auto &edge = graph.edges[e];
    for (unsigned i = 1; i < edge.path.size(); ++i) {
      const auto a = edge.path[i - 1], b = edge.path[i];
      const bool incident = static_cast<int>(edge.from) == selected ||
                            static_cast<int>(edge.to) == selected;
      const auto color =
          marked(highlightedEdges, e) ? linked : incident ? gold
                   : heightColor(((a.y + b.y) * 0.5f - minimum) / range) *
                         (selected >= 0 ? 0.4f : 1.f);
      ribbon(paths, a, b, color, scale, mapper ? 3.0f : 4.0f);
      drawGraphBatch(paths, GL_TRIANGLES);
    }
  }
  drawGraphBatch(paths, GL_TRIANGLES, true);
  graphNodeShader_.use();
  graphNodeShader_.set("screenSpace", true);
  graphNodeShader_.set("mvp", glm::ortho(bounds.x, bounds.y, bounds.z, bounds.w));
  graphNodeShader_.set("height", height);
  graphNodeShader_.set("dimFuture", progressive);
  glEnable(GL_PROGRAM_POINT_SIZE);
  std::vector<RenderVertex> nodes;
  for (unsigned i = 0; i < graph.nodes.size(); ++i) {
    const auto p = graph.nodes[i].position;
    if (p.x < bounds.x - 12 * scale.x || p.x > bounds.y + 12 * scale.x ||
        p.y < bounds.z - 12 * scale.y || p.y > bounds.w + 12 * scale.y)
      continue;
    marker(nodes, p,
         marked(highlightedNodes, i) ? linked : static_cast<int>(i) == selected ? gold
                                         : heightColor((p.y - minimum) / range),
         marked(highlightedNodes, i) ? 10.f : mapper ? 6.5f : 8.5f);
    drawGraphBatch(nodes, GL_POINTS);
  }
  drawGraphBatch(nodes, GL_POINTS, true);

  shader_.use();
  shader_.set("dimFuture", false);
  std::vector<RenderVertex> sweep;
  ribbon(sweep, {bounds.x, height}, {bounds.y, height}, gold * 0.6f, scale,
         1.5f);
  draw(sweep, GL_TRIANGLES);
  graphNodeShader_.use();
  graphNodeShader_.set("dimFuture", false);
  std::vector<RenderVertex> active;
  if (!mapper) {
    for (const auto &edge : graph.edges) {
      for (unsigned i = 1; i < edge.path.size(); ++i) {
        const auto a = edge.path[i - 1], b = edge.path[i];
        if (a.y <= height && height < b.y) {
          const auto p = glm::mix(a, b, (height - a.y) / (b.y - a.y));
          marker(active, p, gold, 5);
          drawGraphBatch(active, GL_POINTS);
        }
      }
    }
  } else {
    for (const auto &node : graph.nodes)
      if (node.lower <= height && height <= node.upper) {
        marker(active, node.position, gold, 4);
        drawGraphBatch(active, GL_POINTS);
      }
  }
  drawGraphBatch(active, GL_POINTS, true);
  if (selected >= 0 && selected < static_cast<int>(graph.nodes.size())) {
    const auto p = graph.nodes[selected].position;
    std::vector<RenderVertex> selection;
    marker(selection, p, gold, 10);
    draw(selection, GL_POINTS);
  }
  glDisable(GL_PROGRAM_POINT_SIZE);
  glDisable(GL_SCISSOR_TEST);
}
} // namespace topology
