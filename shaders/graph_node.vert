#version 330 core
layout(location = 0) in vec3 position;
layout(location = 1) in vec3 normal;
layout(location = 2) in vec3 color;
uniform mat4 mvp;
uniform float viewportHeight;
uniform bool screenSpace;
out vec3 center;
out vec3 nodeColor;
out float radius;
void main() {
    center = position;
    nodeColor = color;
    radius = normal.x;
    gl_Position = mvp * vec4(position, 1.0);
    gl_PointSize = screenSpace ? 2.0 * radius
        : max(2.0, radius * viewportHeight / (tan(radians(21.5)) * gl_Position.w));
}
