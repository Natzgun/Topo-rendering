#version 330 core
in vec3 worldNormal;
in vec3 vertexColor;
in float scalarHeight;
uniform bool lit;
uniform bool dimFuture;
uniform float height;
uniform float alpha;
out vec4 fragmentColor;

void main() {
    vec3 color = vertexColor;
    if (lit) {
        vec3 n = normalize(worldNormal);
        float diffuse = max(dot(n, normalize(vec3(-0.4, 0.8, 1.0))), 0.0);
        color *= 0.40 + 0.60 * diffuse;
    }
    if (dimFuture && scalarHeight > height + 0.0001) color *= 0.25;
    fragmentColor = vec4(color, alpha);
}
