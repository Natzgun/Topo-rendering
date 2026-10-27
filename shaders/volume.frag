#version 330 core
in vec2 uv;
out vec4 color;
uniform sampler3D densityTexture, maskTexture, scalarTexture, coverageTexture;
uniform sampler1D transferTexture;
uniform mat4 inverseView, sceneToVoxel, voxelToPatient, gradientToPatient;
uniform vec3 dimensions;
uniform float windowCenter, windowWidth, opacity, threshold, bandWidth,
    aspectCorrection;
uniform bool showBand, hasSelection, sublevelOnly;
uniform int slice;
uniform bool shading, jitter, smoothMask;
uniform float sampleStepMm;
const vec3 background = vec3(0.055, 0.077, 0.105);
const vec3 gold = vec3(1.0, 0.76, 0.30);

float intensity(vec3 p) {
  return clamp((texture(densityTexture, p).r - windowCenter) /
                       max(windowWidth, 1.0) +
                   0.5,
               0.0, 1.0);
}
float coverage(vec3 p) {
  return smoothMask ? texture(coverageTexture, p).r
                    : step(0.5, round(texture(maskTexture, p).r * 255.0));
}
vec3 illuminate(vec3 c, vec3 p, vec3 viewDirection) {
  vec3 gradient = vec3(0);
  for (int axis = 0; axis < 3; ++axis) {
    vec3 offset = vec3(0);
    offset[axis] = 1.0 / dimensions[axis];
    // Unclamped HU avoids normals disappearing above/below the TF window.
    float hu = (texture(densityTexture, p + offset).r -
                texture(densityTexture, p - offset).r) /
               max(windowWidth, 1.0);
    float boundary =
        smoothMask ? coverage(p + offset) - coverage(p - offset) : 0.0;
    gradient[axis] = -0.5 * (hu * coverage(p) + boundary);
  }
  // Covectors use inverse transpose: index gradients are not physical normals.
  vec3 normal = mat3(gradientToPatient) * gradient;
  if (length(normal) < 1e-6)
    return c;
  normal = normalize(normal);
  if (dot(normal, viewDirection) < 0.0)
    normal = -normal;
  vec3 light = normalize(viewDirection + vec3(0.35, 0.2, 0.5));
  float diffuse = max(dot(normal, light), 0.0);
  float specular =
      pow(max(dot(normal, normalize(light + viewDirection)), 0.0), 32.0);
  return c * (0.3 + 0.7 * diffuse) + vec3(0.12 * specular);
}
void main() {
  if (slice >= 0) {
    vec2 p = uv - 0.5;
    if (aspectCorrection > 1.0)
      p.x *= aspectCorrection;
    else
      p.y /= aspectCorrection;
    p += 0.5;
    if (any(lessThan(p, vec2(0))) || any(greaterThan(p, vec2(1)))) {
      color = vec4(background, 1);
      return;
    }
    vec3 t = vec3(p, (float(slice) + 0.5) / dimensions.z);
    float mask = round(texture(maskTexture, t).r * 255.0);
    vec3 c = vec3(intensity(t));
    bool included = !sublevelOnly || texture(scalarTexture, t).r <= threshold;
    if (sublevelOnly && mask < 0.5)
      c = background;
    if (sublevelOnly && mask > 0.5 && !included)
      c *= 0.22;
    if (mask > 0.5 && included)
      c = mix(c, vec3(0.2, 0.8, 0.75), sublevelOnly ? 0.7 : 0.22);
    if (mask > 1.5 && included)
      c = mix(c, gold, 0.7);
    if (showBand && mask > 0.5 &&
        abs(texture(scalarTexture, t).r - threshold) <= bandWidth)
      c = mix(c, gold, 0.6);
    color = vec4(c, 1);
    return;
  }
  if (opacity <= 0.0) {
    color = vec4(background, 1);
    return;
  }
  vec4 nearPoint = inverseView * vec4(uv * 2.0 - 1.0, -1, 1);
  vec4 farPoint = inverseView * vec4(uv * 2.0 - 1.0, 1, 1);
  vec3 a = (sceneToVoxel * vec4(nearPoint.xyz / nearPoint.w, 1)).xyz;
  vec3 b = (sceneToVoxel * vec4(farPoint.xyz / farPoint.w, 1)).xyz;
  vec3 direction = normalize(b - a);
  // Slab intersection handles rays parallel to a box face explicitly.
  float entry = 0.0, exit = 1e20;
  for (int axis = 0; axis < 3; ++axis) {
    if (abs(direction[axis]) < 1e-7) {
      if (a[axis] < -0.5 || a[axis] > dimensions[axis] - 0.5) {
        color = vec4(background, 1);
        return;
      }
    } else {
      float t0 = (-0.5 - a[axis]) / direction[axis];
      float t1 = (dimensions[axis] - 0.5 - a[axis]) / direction[axis];
      entry = max(entry, min(t0, t1));
      exit = min(exit, max(t0, t1));
    }
  }
  if (exit <= entry) {
    color = vec4(background, 1);
    return;
  }
  float mmPerVoxel = length(mat3(voxelToPatient) * direction);
  // Physical spacing prevents thick-slice directions from taking large steps.
  float stepSize = max(sampleStepMm / mmPerVoxel, (exit - entry) / 4096.0);
  // Stable per-pixel phase: sample inside every complete/partial segment.
  // No frame seed, so the image does not flicker while stationary.
  float phase =
      jitter ? fract(52.9829189 *
                     fract(dot(gl_FragCoord.xy, vec2(0.06711056, 0.00583715))))
             : 0.5;
  vec3 viewDirection = -normalize(mat3(voxelToPatient) * direction);
  vec4 result = vec4(0);
  for (int i = 0; i < 4096; ++i) {
    float segmentStart = entry + float(i) * stepSize;
    if (segmentStart >= exit || result.a > 0.995)
      break;
    float segmentLength = min(stepSize, exit - segmentStart);
    float distance = segmentStart + phase * segmentLength;
    vec3 t = (a + direction * distance + 0.5) / dimensions;
    float mask = round(texture(maskTexture, t).r * 255.0);
    float weight = coverage(t);
    if (weight <= 0.0)
      continue;
    if (sublevelOnly && (mask < 0.5 || texture(scalarTexture, t).r > threshold))
      continue;
    float value = intensity(t);
    // Post-classification: interpolate HU first, then evaluate RGB/extinction.
    float count = float(textureSize(transferTexture, 0));
    vec4 classified =
        texture(transferTexture, (value * (count - 1.0) + 0.5) / count);
    vec3 c = classified.rgb;
    float extinction = classified.a;
    if (hasSelection) {
      if (mask > 1.5) {
        c = gold;
        extinction = max(extinction, 0.25);
      } else
        extinction *= 0.08;
    }
    if (showBand && mask > 0.5 &&
        abs(texture(scalarTexture, t).r - threshold) <= bandWidth) {
      c = gold;
      extinction = max(extinction, 0.25);
    }
    if (extinction <= 0.0)
      continue;
    if (shading)
      c = illuminate(c, t, viewDirection);
    // Coverage fades extinction, never modifies HU, ROI labels or topology.
    float alpha = 1.0 - exp(-extinction * weight * max(opacity, 0.0) *
                            mmPerVoxel * segmentLength);
    result.rgb += (1.0 - result.a) * c * alpha;
    result.a += (1.0 - result.a) * alpha;
  }
  color = vec4(result.rgb + (1.0 - result.a) * background, 1);
}
