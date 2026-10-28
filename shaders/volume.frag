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
uniform bool topologyEnabled;
uniform sampler3D centerVertices, cornerVertices;
uniform samplerBuffer branchRecords, branchTables;
uniform int branchCount, selectedBranch, queryMode;
uniform vec3 queryPosition, pickUv, pickPixel;
uniform bool revealFocus, shadows;
uniform float contextOpacity, focusTransmittance, shadowDistanceMm,
    shadowStrength, ambient;
uniform sampler3D lightingFieldTexture;
uniform bool smoothNormals, ambientOcclusion, linearCompositing;
uniform float normalRadiusMm, aoDistanceMm, aoStrength;
const vec3 background = vec3(0.055, 0.077, 0.105);
const vec3 gold = vec3(1.0, 0.76, 0.30);

vec3 linearColor(vec3 c) {
  c = max(c, vec3(0));
  return mix(c / 12.92, pow((c + 0.055) / 1.055, vec3(2.4)),
             step(vec3(0.04045), c));
}
vec3 displayColor(vec3 c) {
  c = max(c, vec3(0));
  return mix(c * 12.92, 1.055 * pow(c, vec3(1.0 / 2.4)) - 0.055,
             step(vec3(0.0031308), c));
}

// The contour forest and this interpolant share the same twelve tetrahedra.
// Labels are fetched at vertices, never interpolated or rounded at samples.
vec2 contourSample(vec3 p, out vec3 gradient) {
  gradient = vec3(0);
  if (any(lessThan(p, vec3(-0.5))) || any(greaterThan(p, dimensions - 0.5)))
    return vec2(0, -1);
  ivec3 lowCell = ivec3(ceil(p - 0.5)), highCell = ivec3(floor(p + 0.5));
  ivec3 cell = ivec3(-1);
  for (int z = lowCell.z; z <= highCell.z && cell.x < 0; ++z)
    for (int y = lowCell.y; y <= highCell.y && cell.x < 0; ++y)
      for (int x = lowCell.x; x <= highCell.x; ++x) {
        ivec3 q = ivec3(x, y, z);
        if (all(greaterThanEqual(q, ivec3(0))) && all(lessThan(q, ivec3(dimensions))) &&
            texelFetch(centerVertices, q, 0).y >= 0.0) { cell = q; break; }
      }
  if (cell.x < 0) return vec2(0, -1);
  vec3 local = p - vec3(cell);
  int axis = 0;
  for (int a = 1; a < 3; ++a)
    if (abs(local[a]) > abs(local[axis])) axis = a;
  int b = (axis + 1) % 3, c = (axis + 2) % 3;
  ivec3 q = cell;
  q[axis] += local[axis] >= 0.0 ? 1 : 0;
  ivec3 middle = q, end = q;
  middle[local[b] >= local[c] ? b : c] += 1;
  end[b] += 1; end[c] += 1;
  vec2 vertices[4];
  vertices[0] = texelFetch(centerVertices, cell, 0).xy;
  vertices[1] = texelFetch(cornerVertices, q, 0).xy;
  vertices[2] = texelFetch(cornerVertices, middle, 0).xy;
  vertices[3] = texelFetch(cornerVertices, end, 0).xy;
  mat3 inverseBasis = inverse(mat3(vec3(q - cell) - 0.5, vec3(middle - cell) - 0.5,
                                   vec3(end - cell) - 0.5));
  vec3 w = inverseBasis * local;
  gradient = transpose(inverseBasis) * (vec3(vertices[1].x, vertices[2].x, vertices[3].x) - vertices[0].x);
  float value = dot(vec4(1.0 - w.x - w.y - w.z, w),
                   vec4(vertices[0].x, vertices[1].x, vertices[2].x, vertices[3].x));
  int lo = 0, hi = 0;
  for (int i = 1; i < 4; ++i) {
    if (vertices[i].x < vertices[lo].x) lo = i;
    if (vertices[i].x > vertices[hi].x) hi = i;
  }
  int l = int(vertices[lo].y), h = int(vertices[hi].y);
  if (value == vertices[lo].x) return vec2(value, l);
  if (value == vertices[hi].x) return vec2(value, h);
  for (int step = 0; step < branchCount && l != h; ++step) {
    vec4 a = texelFetch(branchRecords, 2 * l), d = texelFetch(branchRecords, 2 * h);
    if (a.y >= d.y) {
      if (value < a.z) return vec2(value, l);
      l = int(a.x);
    } else {
      if (value > d.z) return vec2(value, h);
      h = int(d.x);
    }
    if (l < 0 || h < 0) return vec2(value, -1);
  }
  return vec2(value, l);
}
vec2 contourSample(vec3 p) {
  vec3 gradient;
  return contourSample(p, gradient);
}
vec4 optical(float value, int branch) {
  float normalized = clamp((value - windowCenter) / max(windowWidth, 1.0) + 0.5, 0.0, 1.0);
  int offset = branch < 0 ? -1 : int(texelFetch(branchRecords, 2 * branch + 1).x);
  if (offset < 0) {
    float count = float(textureSize(transferTexture, 0));
    return texture(transferTexture, (normalized * (count - 1.0) + 0.5) / count);
  }
  float index = normalized * 511.0;
  int a = int(floor(index)), b = min(a + 1, 511);
  return mix(texelFetch(branchTables, offset + a), texelFetch(branchTables, offset + b), fract(index));
}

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
float domainCoverage(vec3 p, int branch) {
  if (!topologyEnabled) return coverage(p);
  if (branch < 0) return 0.0;
  // Fade extinction only inside the retained PL domain. The half-coverage
  // boundary reaches zero rather than terminating at nonzero opacity.
  // Classification and branch IDs remain exact; no outside samples are added.
  return smoothMask ? smoothstep(0.5, 1.0, texture(coverageTexture, p).r) : 1.0;
}
float lightingCoverage(vec3 p) {
  return any(lessThan(p, vec3(0))) || any(greaterThan(p, vec3(1)))
             ? 0.0 : texture(lightingFieldTexture, p).g;
}
float lightingScalar(vec3 p) {
  vec2 field = texture(lightingFieldTexture, p).rg;
  return field.r / max(field.g, 1e-6);
}
bool focus(int branch) {
  return topologyEnabled && branch >= 0 && selectedBranch >= 0 &&
         int(texelFetch(branchRecords, 2 * branch).w) == selectedBranch;
}
// Shared by primary rays, focus prepass and secondary light rays.
vec4 materialAt(vec3 p, out int branch, out vec3 gradient) {
  gradient = vec3(0);
  branch = -1;
  if (any(lessThan(p, vec3(0))) || any(greaterThan(p, vec3(1))))
    return vec4(0);
  vec2 sample = topologyEnabled ? contourSample(p * dimensions - 0.5, gradient) : vec2(0, -1);
  branch = int(sample.y);
  float weight = domainCoverage(p, branch);
  float mask = round(texture(maskTexture, p).r * 255.0);
  if (weight <= 0.0 || (sublevelOnly && (mask < 0.5 || texture(scalarTexture, p).r > threshold)))
    return vec4(0);
  vec4 m = optical(topologyEnabled ? sample.x : texture(densityTexture, p).r, branch);
  if (topologyEnabled && selectedBranch >= 0) {
    if (focus(branch)) m.rgb = mix(m.rgb, gold, 0.2);
    else m.a *= contextOpacity;
  }
  if (hasSelection) {
    if (mask > 1.5) { m.rgb = gold; m.a = max(m.a, 0.25); }
    else m.a *= contextOpacity;
  }
  if (showBand && mask > 0.5 &&
      abs((topologyEnabled ? sample.x : texture(scalarTexture, p).r) - threshold) <= bandWidth) {
    m.rgb = gold; m.a = max(m.a, 0.25);
  }
  m.a *= weight;
  return m;
}
// Bounded single-direction attenuation, not multiple-scattering/path tracing.
float lightTransmission(vec3 p, vec3 light) {
  vec3 indexDirection = transpose(mat3(gradientToPatient)) * light;
  float lengthMm = shadowDistanceMm;
  vec3 indexPosition = p * dimensions - 0.5;
  for (int axis = 0; axis < 3; ++axis) {
    if (abs(indexDirection[axis]) < 1e-7) continue;
    float boundary = indexDirection[axis] > 0.0 ? dimensions[axis] - 0.5 : -0.5;
    lengthMm = min(lengthMm, (boundary - indexPosition[axis]) / indexDirection[axis]);
  }
  float ds = max(lengthMm, 0.0) / 12.0;
  float tau = 0.0;
  for (int i = 0; i < 12; ++i) {
    int branch; vec3 gradient;
    vec3 q = p + indexDirection * ((float(i) + 0.5) * ds) / dimensions;
    tau += materialAt(q, branch, gradient).a * max(opacity, 0.0) * ds;
  }
  return exp(-tau);
}
// Deterministic four-direction hemispherical transmittance estimate. This is
// a local volume AO approximation, not the paper's surface-SDF precomputation.
float ambientTransmission(vec3 p, vec3 normal) {
  vec3 helper = abs(normal.z) < 0.9 ? vec3(0, 0, 1) : vec3(0, 1, 0);
  vec3 tangent = normalize(cross(normal, helper));
  vec3 bitangent = cross(normal, tangent);
  float transmission = 0.0;
  for (int ray = 0; ray < 4; ++ray) {
    vec3 lateral = ray == 0 ? tangent : ray == 1 ? -tangent : ray == 2 ? bitangent : -bitangent;
    vec3 direction = transpose(mat3(gradientToPatient)) * normalize(normal + lateral);
    float tau = 0.0;
    float ds = aoDistanceMm / 4.0;
    for (int i = 0; i < 4; ++i) {
      int branch; vec3 gradient;
      vec3 q = p + direction * ((float(i) + 0.5) * ds) / dimensions;
      tau += materialAt(q, branch, gradient).a * max(opacity, 0.0) * ds;
    }
    transmission += exp(-tau);
  }
  return mix(1.0, transmission * 0.25, aoStrength);
}
vec3 lightingNormal(vec3 p, vec3 plGradient) {
  vec3 gradient = vec3(0);
  if (smoothNormals) {
    // Physical-radius central differences smooth lighting, not scalar data or
    // the topological domain. Mask coverage supplies boundary orientation even
    // for constant-HU organs whose scalar gradient vanishes.
    for (int axis = 0; axis < 3; ++axis) {
      float radius = normalRadiusMm / length(voxelToPatient[axis].xyz);
      vec3 offset = vec3(0); offset[axis] = radius / dimensions[axis];
      float scalar = (lightingScalar(p + offset) - lightingScalar(p - offset)) /
                     max(windowWidth, 1.0);
      float boundary = lightingCoverage(p + offset) - lightingCoverage(p - offset);
      gradient[axis] = -(scalar * lightingCoverage(p) + boundary) / (2.0 * radius);
    }
  }
  else if (topologyEnabled) gradient = -plGradient / max(windowWidth, 1.0);
  else for (int axis = 0; axis < 3; ++axis) {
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
  return mat3(gradientToPatient) * gradient;
}
vec3 illuminate(vec3 c, vec3 p, vec3 viewDirection, vec3 plGradient) {
  vec3 normal = lightingNormal(p, plGradient);
  vec3 light = normalize(viewDirection + vec3(0.35, 0.2, 0.5));
  float transmission = shadows ? mix(1.0, lightTransmission(p, light), shadowStrength) : 1.0;
  if (length(normal) < 1e-6) {
    float ao = ambientOcclusion ? ambientTransmission(p, viewDirection) : 1.0;
    return c * (ambient * ao + (1.0 - ambient) * transmission);
  }
  normal = normalize(normal);
  if (dot(normal, viewDirection) < 0.0)
    normal = -normal;
  float diffuse = max(dot(normal, light), 0.0);
  float specular =
      pow(max(dot(normal, normalize(light + viewDirection)), 0.0), 32.0);
  float ao = ambientOcclusion ? ambientTransmission(p, normal) : 1.0;
  return c * (ambient * ao + (1.0 - ambient) * diffuse * transmission) +
         vec3(0.12 * specular * transmission);
}
void main() {
  vec2 screenUv = (queryMode == 1 || queryMode == 3) ? pickUv.xy : uv;
  // Query misses must never return display background interpreted as an ID.
  vec4 empty = queryMode == 3 ? vec4(-1, 0, 1, 0) : queryMode == 1 ? vec4(0) : vec4(background, 1);
  if (queryMode == 2) {
    vec2 sample = contourSample(queryPosition);
    color = vec4(sample.y + 1.0, sample.x, 0, 1);
    return;
  }
  if (slice >= 0) {
    vec2 p = screenUv - 0.5;
    if (aspectCorrection > 1.0)
      p.x *= aspectCorrection;
    else
      p.y /= aspectCorrection;
    p += 0.5;
    if (any(lessThan(p, vec2(0))) || any(greaterThan(p, vec2(1)))) {
      color = empty;
      return;
    }
    vec3 t = vec3(p, (float(slice) + 0.5) / dimensions.z);
    if (topologyEnabled && queryMode == 1) {
      vec2 sample = contourSample(t * dimensions - 0.5);
      int branch = int(sample.y);
      color = vec4(branch < 0 ? 0.0 : texelFetch(branchRecords, 2 * branch).w + 1.0, 0, 0, 1);
      return;
    }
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
    if (topologyEnabled && selectedBranch >= 0) {
      vec2 sample = contourSample(t * dimensions - 0.5);
      if (sample.y >= 0.0 && int(texelFetch(branchRecords, 2 * int(sample.y)).w) == selectedBranch)
        c = mix(c, gold, 0.7);
    }
    if (showBand && mask > 0.5 &&
        abs(texture(scalarTexture, t).r - threshold) <= bandWidth)
      c = mix(c, gold, 0.6);
    color = vec4(c, 1);
    return;
  }
  if (opacity <= 0.0) {
    color = empty;
    return;
  }
  vec4 nearPoint = inverseView * vec4(screenUv * 2.0 - 1.0, -1, 1);
  vec4 farPoint = inverseView * vec4(screenUv * 2.0 - 1.0, 1, 1);
  vec3 a = (sceneToVoxel * vec4(nearPoint.xyz / nearPoint.w, 1)).xyz;
  vec3 b = (sceneToVoxel * vec4(farPoint.xyz / farPoint.w, 1)).xyz;
  vec3 direction = normalize(b - a);
  // Slab intersection handles rays parallel to a box face explicitly.
  float entry = 0.0, exit = 1e20;
  for (int axis = 0; axis < 3; ++axis) {
    if (abs(direction[axis]) < 1e-7) {
      if (a[axis] < -0.5 || a[axis] > dimensions[axis] - 0.5) {
        color = empty;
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
    color = empty;
    return;
  }
  float mmPerVoxel = length(mat3(voxelToPatient) * direction);
  // Physical spacing prevents thick-slice directions from taking large steps.
  float stepSize = max(sampleStepMm / mmPerVoxel, (exit - entry) / 4096.0);
  // Stable per-pixel phase: sample inside every complete/partial segment.
  // No frame seed, so the image does not flicker while stationary.
  float phase =
      jitter ? fract(52.9829189 *
                     fract(dot((queryMode == 1 || queryMode == 3) ? pickPixel.xy : gl_FragCoord.xy, vec2(0.06711056, 0.00583715))))
             : 0.5;
  vec3 viewDirection = -normalize(mat3(voxelToPatient) * direction);
  float foregroundScale = 1.0, focusDistance = exit + 1.0;
  if (revealFocus && topologyEnabled && selectedBranch >= 0) {
    float tau = 0.0;
    // Solve exp(-scale * tau) >= desired transmittance, retaining the
    // largest foreground extinction satisfying the constraint on this ray.
    for (int i = 0; i < 4096; ++i) {
      float start = entry + float(i) * stepSize;
      if (start >= exit) break;
      float ds = min(stepSize, exit - start);
      float distance = start + phase * ds;
      int branch; vec3 gradient;
      vec4 m = materialAt((a + direction * distance + 0.5) / dimensions, branch, gradient);
      if (focus(branch) && m.a > 0.0) {
        focusDistance = distance;
        foregroundScale = min(1.0, -log(focusTransmittance) / max(tau, 1e-8));
        break;
      }
      tau += m.a * max(opacity, 0.0) * mmPerVoxel * ds;
    }
  }
  float firstFocusTransmission = -1.0;
  vec4 result = vec4(0);
  for (int i = 0; i < 4096; ++i) {
    float segmentStart = entry + float(i) * stepSize;
    if (segmentStart >= exit || (queryMode != 3 && result.a > 0.995))
      break;
    float segmentLength = min(stepSize, exit - segmentStart);
    float distance = segmentStart + phase * segmentLength;
    vec3 t = (a + direction * distance + 0.5) / dimensions;
    vec3 plGradient; int branch;
    vec4 classified = materialAt(t, branch, plGradient);
    vec3 c = classified.rgb;
    if (linearCompositing) c = linearColor(c);
    float extinction = classified.a;
    if (extinction <= 0.0)
      continue;
    if (distance < focusDistance) extinction *= foregroundScale;
    if (focus(branch) && firstFocusTransmission < 0.0)
      firstFocusTransmission = 1.0 - result.a;
    if (shading)
      c = illuminate(c, t, viewDirection, plGradient);
    // Coverage fades extinction, never modifies HU, ROI labels or topology.
    float alpha = 1.0 - exp(-extinction * max(opacity, 0.0) *
                            mmPerVoxel * segmentLength);
    if (queryMode == 1 && alpha >= 0.01) {
      color = vec4(branch < 0 ? 0.0 : texelFetch(branchRecords, 2 * branch).w + 1.0, 0, 0, 1);
      return;
    }
    result.rgb += (1.0 - result.a) * c * alpha;
    result.a += (1.0 - result.a) * alpha;
  }
  vec3 composite = result.rgb + (1.0 - result.a) *
                   (linearCompositing ? linearColor(background) : background);
  if (linearCompositing) composite = displayColor(composite);
  color = queryMode == 3 ? vec4(firstFocusTransmission, result.a, foregroundScale, firstFocusTransmission >= 0.0 ? 1.0 : 0.0) :
          queryMode == 1 ? vec4(0) : vec4(composite, 1);
}
