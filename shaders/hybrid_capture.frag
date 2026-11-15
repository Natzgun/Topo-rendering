#version 430 core
layout(early_fragment_tests) in;
layout(r32ui, binding = 0) uniform uimage2D headPointers;
struct SurfaceNode { vec4 material; float depth; uint next; uint label; uint pad; };
layout(std430, binding = 0) buffer SurfaceNodes { SurfaceNode nodes[]; };
layout(std430, binding = 1) buffer SurfaceCounters { uint fragments; uint overflow; uint longLists; };
uniform vec3 viewportOrigin, surfaceColors[7];
uniform bool surfaceVisible[7];
uniform float surfaceOpacity;
uniform int nodeCapacity;
flat in uint surfaceLabel;
void main() {
  if (!surfaceVisible[surfaceLabel] || surfaceOpacity <= 0.0) discard;
  uint index = atomicAdd(fragments, 1u);
  if (index >= uint(nodeCapacity)) { atomicAdd(overflow, 1u); return; }
  ivec2 pixel = ivec2(gl_FragCoord.xy - viewportOrigin.xy);
  uint previous = imageAtomicExchange(headPointers, pixel, index);
  nodes[index].material = vec4(surfaceColors[surfaceLabel], surfaceOpacity);
  nodes[index].depth = gl_FragCoord.z;
  nodes[index].next = previous;
  nodes[index].label = surfaceLabel;
}
