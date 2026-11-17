#version 330 core
in vec3 center;
in vec3 nodeColor;
uniform bool dimFuture;
uniform float height;
out vec4 color;
void main() {
    vec2 p = vec2(gl_PointCoord.x, 1.0 - gl_PointCoord.y) * 2.0 - 1.0;
    float r2 = dot(p, p);
    if (r2 > 1.0) discard;
    vec3 c = nodeColor;
    if (dimFuture && center.y > height + 0.0001) c *= 0.25;
    color = vec4(c, 1.0);
}
