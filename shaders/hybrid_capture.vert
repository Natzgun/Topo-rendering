#version 430 core
layout(location = 0) in vec3 voxelPosition;
layout(location = 1) in uint label;
uniform mat4 voxelToClip;
flat out uint surfaceLabel;
void main() {
  gl_Position = voxelToClip * vec4(voxelPosition, 1);
  surfaceLabel = label;
}
