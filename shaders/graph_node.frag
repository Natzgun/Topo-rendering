#version 330 core
in vec3 center;
in vec3 nodeColor;
in float radius;
uniform mat4 mvp;
uniform vec3 towardEye, cameraRight, cameraUp;
uniform bool screenSpace, dimFuture;
uniform float height;
out vec4 color;
void main() {
    vec2 p = vec2(gl_PointCoord.x, 1.0 - gl_PointCoord.y) * 2.0 - 1.0;
    float r2 = dot(p, p);
    if (r2 > 1.0) discard;
    if (screenSpace) {
        vec3 c = nodeColor;
        if (dimFuture && center.y > height + 0.0001) c *= 0.25;
        color = vec4(c, 1.0);
        gl_FragDepth = gl_FragCoord.z;
        return;
    }
    vec3 n = vec3(p, sqrt(1.0 - r2));
    vec3 surface = center + radius * (cameraRight * n.x + cameraUp * n.y + towardEye * n.z);
    vec4 clip = mvp * vec4(surface, 1.0);
    gl_FragDepth = clip.z / clip.w * 0.5 + 0.5;
    float diffuse = max(0.0, dot(n, normalize(vec3(-0.4, 0.6, 1.0))));
    float shine = pow(max(0.0, dot(n, normalize(vec3(-0.3, 0.45, 1.4)))), 36.0);
    color = vec4(nodeColor * (0.48 + 0.52 * diffuse) + 0.22 * shine, 1.0);
}
