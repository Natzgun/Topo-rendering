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

glm::vec2 Renderer::graphPosition(glm::vec2 pixel, glm::vec2 size,
                                  float minimum, float maximum) {
  return GraphView2D{}.position(pixel, size, minimum, maximum);
}

void Renderer::drawGraph(Viewport viewport, const Graph &graph, float minimum,
                         float maximum, float height, bool progressive,
                         int selected, bool mapper, const GraphView2D &view,
                         const std::vector<uint8_t> &highlightedNodes,
                         const std::vector<uint8_t> &highlightedEdges,
                         const std::function<glm::vec4(unsigned, float)> &edgeMaterial,
                         bool showSweep, const std::vector<float> &edgeWidths,
                         const std::vector<uint8_t> &contextEdges,
                         const std::vector<glm::vec4> &edgeColors,
                         const std::vector<glm::vec4> &nodeColors) {
  const auto assigned = [](const std::vector<glm::vec4> &colors, unsigned i) {
    return i < colors.size() && colors[i].a > 0;
  };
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
      if (edgeMaterial) {
        if (std::max(a.y, b.y) < bounds.z || std::min(a.y, b.y) > bounds.w ||
            std::max(a.x, b.x) < bounds.x || std::min(a.x, b.x) > bounds.y)
          continue;
        // Material color is never replaced by the selection tint. Outlines
        // communicate selection/linking; zero-extinction material is dashed
        // over a neutral path, so transparent regions remain navigable.
        const auto outline = marked(highlightedEdges, e)
            ? highlightedEdges[e] == 2 ? gold : linked : incident ? gold : muted;
        ribbon(paths, a, b, outline, scale, 8.f);
        const unsigned pieces = unsigned(std::clamp(std::ceil(std::abs(b.y - a.y)/scale.y/8.f), 1.f, 64.f));
        for (unsigned piece = 0; piece < pieces; ++piece) {
          const auto low = glm::mix(a, b, float(piece)/pieces);
          const auto high = glm::mix(a, b, float(piece + 1)/pieces);
          const auto material = edgeMaterial(e, (low.y + high.y)*.5f);
          if (material.w > 0 || piece % 2 == 0)
            ribbon(paths, low, high, glm::vec3(material), scale, 4.f);
        }
        drawGraphBatch(paths, GL_TRIANGLES);
        continue;
      }
      // Context edges (the trunk) are neutral gray; width can encode subtree volume.
      const bool context = e < contextEdges.size() && contextEdges[e];
      const float width = e < edgeWidths.size() ? edgeWidths[e] : mapper ? 3.0f : 4.0f;
      if (assigned(edgeColors, e)) {
        // An assigned colour stays visible whatever is selected; a gold rim marks the selection.
        if (incident || marked(highlightedEdges, e))
          ribbon(paths, a, b, marked(highlightedEdges, e) ? linked : gold, scale, width + 4.f);
        ribbon(paths, a, b, glm::vec3(edgeColors[e]), scale, std::max(width, 5.f));
        drawGraphBatch(paths, GL_TRIANGLES);
        continue;
      }
      const auto color =
          marked(highlightedEdges, e) ? linked : incident ? gold
                   : context ? muted * 0.9f
                   : heightColor(((a.y + b.y) * 0.5f - minimum) / range) *
                         (selected >= 0 ? 0.4f : 1.f);
      ribbon(paths, a, b, color, scale, width);
      drawGraphBatch(paths, GL_TRIANGLES);
    }
  }
  drawGraphBatch(paths, GL_TRIANGLES, true);
  graphNodeShader_.use();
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
                                         : assigned(nodeColors, i) ? glm::vec3(nodeColors[i])
                                         : heightColor((p.y - minimum) / range),
         marked(highlightedNodes, i) ? 10.f : assigned(nodeColors, i) ? 11.f :
         graph.nodes[i].interval == GraphNode::superarcRegionInterval ? 4.f :
         mapper ? 6.5f : 8.5f);
    drawGraphBatch(nodes, GL_POINTS);
  }
  drawGraphBatch(nodes, GL_POINTS, true);

  if (showSweep) {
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
  }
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
