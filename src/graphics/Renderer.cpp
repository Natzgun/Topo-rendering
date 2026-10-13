#include "topology/graphics/Renderer.hpp"
#include <glm/gtc/matrix_transform.hpp>
#include <algorithm>
#include <cmath>

namespace topology {
namespace {
const glm::vec3 gold(1.0f, 0.76f, 0.30f);
const glm::vec3 muted(0.20f, 0.27f, 0.34f);

RenderVertex vertex(glm::vec3 position, glm::vec3 color) { return {position, {0, 0, 1}, color}; }
void line(std::vector<RenderVertex>& vertices, glm::vec3 a, glm::vec3 b, glm::vec3 color) {
    vertices.push_back(vertex(a, color));
    vertices.push_back(vertex(b, color));
}

// Screen-space thickness through triangles is portable; wide GL_LINES is not.
void ribbon(std::vector<RenderVertex>& out, glm::vec2 a, glm::vec2 b,
            glm::vec3 color, glm::vec2 worldPerPixel, float pixels) {
    const glm::vec2 screenDelta = (b - a) / worldPerPixel;
    if (glm::length(screenDelta) < 1e-6f) return;
    const glm::vec2 n = glm::normalize(glm::vec2(-screenDelta.y, screenDelta.x)) * worldPerPixel * pixels * 0.5f;
    for (auto p : {a - n, b - n, b + n, a - n, b + n, a + n})
        out.push_back(vertex({p.x, p.y, 0}, color));
}

void disc(std::vector<RenderVertex>& out, glm::vec2 center, glm::vec3 color,
          glm::vec2 worldPerPixel, float radius) {
    for (int i = 0; i < 24; ++i) {
        const float a = 6.2831853f * i / 24;
        const float b = 6.2831853f * (i + 1) / 24;
        for (auto p : {center, center + glm::vec2(std::cos(a), std::sin(a)) * worldPerPixel * radius,
                      center + glm::vec2(std::cos(b), std::sin(b)) * worldPerPixel * radius})
            out.push_back(vertex({p.x, p.y, 0}, color));
    }
}
}

glm::vec3 heightColor(float t) {
    t = std::clamp(t, 0.0f, 1.0f);
    const glm::vec3 low(0.24f, 0.40f, 0.94f), middle(0.19f, 0.83f, 0.76f), high(0.98f, 0.65f, 0.32f);
    return t < 0.5f ? glm::mix(low, middle, t * 2) : glm::mix(middle, high, (t - 0.5f) * 2);
}

glm::mat4 Camera::matrix(float aspect) const {
    const glm::vec3 eye(distance * std::cos(pitch) * std::sin(yaw),
        distance * std::sin(pitch), distance * std::cos(pitch) * std::cos(yaw));
    return glm::perspective(glm::radians(43.0f), aspect, 0.1f, 40.0f) *
        glm::lookAt(eye, glm::vec3(0), glm::vec3(0, 1, 0));
}

Renderer::Renderer() : shader_(std::string(TOPOLOGY_SHADER_DIR) + "/color.vert",
                               std::string(TOPOLOGY_SHADER_DIR) + "/color.frag") {}

void Renderer::setSurface(const SurfaceMesh& mesh, const std::vector<unsigned>* highlighted) {
    std::vector<bool> selected(mesh.vertices.size(), false);
    if (highlighted) for (unsigned id : *highlighted) selected.at(id) = true;
    std::vector<RenderVertex> vertices;
    for (unsigned i = 0; i < mesh.vertices.size(); ++i) {
        const auto& v = mesh.vertices[i];
        auto color = heightColor((v.position.y - mesh.minHeight) / (mesh.maxHeight - mesh.minHeight));
        if (highlighted) color = selected[i] ? gold : color * 0.22f;
        vertices.push_back({v.position, v.normal, color});
    }
    std::vector<unsigned> indices;
    for (const auto& triangle : mesh.triangles)
        indices.insert(indices.end(), triangle.begin(), triangle.end());
    surface_.upload(vertices, indices);
}

void Renderer::begin(Viewport viewport, const glm::mat4& matrix) {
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

void Renderer::draw(const std::vector<RenderVertex>& vertices, GLenum primitive) {
    dynamic_.upload(vertices);
    dynamic_.draw(primitive);
}

void Renderer::drawSurface(Viewport viewport, const Camera& camera, const LevelSet& level,
                           float height, bool plane, bool wireframe, bool dimFuture) {
    begin(viewport, camera.matrix(static_cast<float>(viewport.width) / viewport.height));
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
        for (auto p : {a, b, c, a, c, d}) sheet.push_back(vertex(p, gold));
        glDepthMask(GL_FALSE);
        shader_.set("alpha", 0.11f);
        draw(sheet, GL_TRIANGLES);
        shader_.set("alpha", 0.55f);
        std::vector<RenderVertex> border;
        line(border, a, b, gold); line(border, b, c, gold);
        line(border, c, d, gold); line(border, d, a, gold);
        draw(border, GL_LINES);
        glDepthMask(GL_TRUE);
    }
    // X-ray contours keep the whole level set visible through the surface.
    glDisable(GL_DEPTH_TEST);
    shader_.set("alpha", 1.0f);
    std::vector<RenderVertex> contour;
    for (const auto& segment : level.segments) line(contour, segment.a, segment.b, gold);
    draw(contour, GL_LINES);
    glDisable(GL_SCISSOR_TEST);
}

glm::vec2 Renderer::graphPosition(glm::vec2 pixel, glm::vec2 size, float minimum, float maximum) {
    const float padding = (maximum - minimum) * 0.13f;
    return {-1.35f + pixel.x / size.x * 2.7f,
        maximum + padding - pixel.y / size.y * (maximum - minimum + 2 * padding)};
}

void Renderer::drawGraph(Viewport viewport, const Graph& graph, float minimum, float maximum,
                         float height, bool progressive, int selected, bool mapper) {
    const float range = maximum - minimum, padding = range * 0.13f;
    begin(viewport, glm::ortho(-1.35f, 1.35f, minimum - padding, maximum + padding));
    glDisable(GL_DEPTH_TEST);
    const glm::vec2 scale(2.7f / viewport.width, (range + padding * 2) / viewport.height);
    std::vector<RenderVertex> grid;
    for (int i = 0; i <= 8; ++i) {
        const float y = minimum + range * i / 8;
        ribbon(grid, {-1.22f, y}, {1.22f, y}, muted * 0.50f, scale, 1);
    }
    ribbon(grid, {-1.13f, minimum}, {-1.13f, maximum}, muted, scale, 1);
    draw(grid, GL_TRIANGLES);

    if (mapper) {
        std::vector<RenderVertex> cover;
        int previousInterval = -1;
        for (const auto& node : graph.nodes) {
            if (node.interval == previousInterval) continue;
            previousInterval = node.interval;
            const float x = -1.20f + 0.13f * (node.interval % 2);
            ribbon(cover, {x, node.lower}, {x, node.upper},
                heightColor(((node.lower + node.upper) * 0.5f - minimum) / range), scale, 7);
        }
        draw(cover, GL_TRIANGLES);
    }

    std::vector<RenderVertex> paths;
    for (const auto& edge : graph.edges) {
        for (unsigned i = 1; i < edge.path.size(); ++i) {
            const auto a = edge.path[i - 1], b = edge.path[i];
            const auto color = heightColor(((a.y + b.y) * 0.5f - minimum) / range);
            ribbon(paths, a, b, color, scale, mapper ? 3.0f : 4.0f);
        }
    }
    shader_.set("height", height);
    shader_.set("dimFuture", progressive);
    draw(paths, GL_TRIANGLES);
    std::vector<RenderVertex> nodes;
    for (unsigned i = 0; i < graph.nodes.size(); ++i) {
        const auto p = graph.nodes[i].position;
        disc(nodes, p, static_cast<int>(i) == selected ? gold : heightColor((p.y - minimum) / range),
            scale, mapper ? 6.5f : 8.5f);
    }
    draw(nodes, GL_TRIANGLES);

    shader_.set("dimFuture", false);
    std::vector<RenderVertex> sweep;
    ribbon(sweep, {-1.22f, height}, {1.22f, height}, gold * 0.6f, scale, 1.5f);
    draw(sweep, GL_TRIANGLES);
    std::vector<RenderVertex> active;
    if (!mapper) {
        for (const auto& edge : graph.edges) {
            for (unsigned i = 1; i < edge.path.size(); ++i) {
                const auto a = edge.path[i - 1], b = edge.path[i];
                if (a.y <= height && height < b.y) {
                    const auto p = glm::mix(a, b, (height - a.y) / (b.y - a.y));
                    disc(active, p, gold, scale, 5);
                }
            }
        }
    } else {
        for (const auto& node : graph.nodes)
            if (node.lower <= height && height <= node.upper)
                disc(active, node.position, gold, scale, 4);
    }
    draw(active, GL_TRIANGLES);
    if (selected >= 0 && selected < static_cast<int>(graph.nodes.size())) {
        const auto p = graph.nodes[selected].position;
        std::vector<RenderVertex> selection;
        disc(selection, p, gold, scale, 10);
        draw(selection, GL_TRIANGLES);
    }
    glDisable(GL_SCISSOR_TEST);
}
} // namespace topology
