#version 330 core
#ifdef GL_ARB_gpu_shader_fp64
#extension GL_ARB_gpu_shader_fp64 : enable
#endif
in vec2 uv;
out vec4 color;
uniform sampler3D densityTexture, maskTexture, scalarTexture, coverageTexture;
uniform sampler3D anatomicalContextTexture;
// Displayed HU (original CT). densityTexture may hold the analysis field used
// for topology; colour, opacity and slices always use the acquired values.
uniform sampler3D renderTexture;
uniform bool separateRenderField; // true only when an analysis field replaced density.
uniform sampler3D segmentationTexture;
uniform bool segmentationGuideEnabled, segmentationVisible[7];
uniform vec3 segmentationColors[7];
uniform float segmentationOpacity;
uniform bool anatomicalContextEnabled, anatomicalContextAvailable;
uniform float anatomicalContextExtinction;
uniform sampler1D transferTexture, nodeTransferTexture;
uniform usampler3D discreteGroups;
uniform samplerBuffer discreteMaterials;
uniform bool hasDiscreteMaterials;
uniform bool nodeHighlight, hasNodeTransfer;
uniform mat4 inverseView, sceneToVoxel, voxelToPatient, gradientToPatient;
uniform vec3 dimensions;
uniform float windowCenter, windowWidth, opacity, threshold, bandWidth,
    aspectCorrection;
uniform bool showBand, hasSelection, tintVolumeSelection, sublevelOnly;
uniform int slice;
uniform bool referenceSlice;
uniform bool shading, jitter, smoothMask;
uniform float sampleStepMm;
uniform bool topologyEnabled;
uniform sampler3D centerVertices;
uniform samplerBuffer branchRecords, branchTables;
uniform int branchCount, selectedBranch, queryMode;
uniform usamplerBuffer branchSelection;
uniform bool branchSelectionActive;
uniform bool trilinearMode;
uniform bool nativeUniformMaterial;
uniform bool cancellationEnabled;
uniform samplerBuffer cancellationRecords;
uniform vec3 queryPosition, pickUv, pickPixel;
uniform bool revealFocus, focusAtMaskEntry, shadows;
uniform bool desaturateContext;
uniform bool sliceAnalysisField; // Axial slice reads densityTexture (analysis field) instead of renderTexture.
uniform bool coloredOnly; // Only user-coloured regions and the current selection are drawn.
uniform float contextOpacity, focusTransmittance, shadowDistanceMm,
    shadowStrength, ambient;
uniform sampler3D lightingFieldTexture;
uniform bool smoothNormals, ambientOcclusion, linearCompositing;
uniform float normalRadiusMm, aoDistanceMm, aoStrength;
uniform bool hybridEnabled, hybridVolume;
uniform vec3 hybridViewportOrigin;
#ifdef HYBRID_PPLL
layout(r32ui, binding = 0) uniform uimage2D headPointers;
struct SurfaceNode { vec4 material; float depth; uint next; uint label; uint pad; };
layout(std430, binding = 0) readonly buffer SurfaceNodes { SurfaceNode nodes[]; };
layout(std430, binding = 1) buffer SurfaceCounters { uint fragments; uint overflow; uint longLists; };
const int maxSurfaceLayers = 128;
float surfaceDistances[maxSurfaceLayers];
vec4 surfaceMaterials[maxSurfaceLayers];
uint surfaceLabels[maxSurfaceLayers];
#endif
int surfaceCount = 0, surfaceCursor = 0;
const vec3 background = vec3(0.055, 0.077, 0.105);
const vec3 gold = vec3(1.0, 0.76, 0.30);
const vec3 nodeYellow = vec3(1.0, 0.86, 0.10);
const vec3 liverContextColor = vec3(0.10, 0.65, 0.68);
const vec3 tumorColor = vec3(1.0, 0.24, 0.04);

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

// Both meshes and DVR use unpremultiplied materials and a premultiplied
// front-to-back accumulator. Surface alpha is NOT a volume extinction.
void blendMaterial(inout vec4 result, vec4 material) {
  result.rgb += (1.0 - result.a) * material.rgb * material.a;
  result.a += (1.0 - result.a) * material.a;
}
vec4 finishedComposite(vec4 result) {
  vec3 c = result.rgb + (1.0 - result.a) *
           (linearCompositing ? linearColor(background) : background);
  return vec4(linearCompositing ? displayColor(c) : c, 1);
}
bool loadSurfaces(vec2 screenUv, vec3 rayOrigin, vec3 rayDirection) {
#ifdef HYBRID_PPLL
  if (hybridEnabled) {
    // A globally exhausted pool invalidates this frame, not just its last objects.
    if (overflow > 0u) return false;
    uint index = imageLoad(headPointers, ivec2(gl_FragCoord.xy - hybridViewportOrigin.xy)).r;
    while (index != 0xffffffffu && surfaceCount < maxSurfaceLayers) {
      SurfaceNode node = nodes[index];
      vec4 scene = inverseView * vec4(screenUv * 2.0 - 1.0, node.depth * 2.0 - 1.0, 1);
      vec3 voxel = (sceneToVoxel * vec4(scene.xyz / scene.w, 1)).xyz;
      float distance = dot(voxel - rayOrigin, rayDirection);
      // Camera/near-plane clipping was already performed by rasterization.
      int j = surfaceCount;
      while (j > 0 && (surfaceDistances[j-1] > distance ||
             (surfaceDistances[j-1] == distance && surfaceLabels[j-1] > node.label))) {
        surfaceDistances[j] = surfaceDistances[j-1];
        surfaceMaterials[j] = surfaceMaterials[j-1];
        surfaceLabels[j] = surfaceLabels[j-1];
        --j;
      }
      surfaceDistances[j] = distance;
      surfaceMaterials[j] = vec4(linearCompositing ? linearColor(node.material.rgb) : node.material.rgb,
                                 node.material.a);
      surfaceLabels[j] = node.label;
      ++surfaceCount;
      index = node.next;
    }
    if (index != 0xffffffffu) { atomicAdd(longLists, 1u); return false; }
  }
#endif
  return true;
}
float nextSurfaceDistance() {
#ifdef HYBRID_PPLL
  if (surfaceCursor < surfaceCount) return surfaceDistances[surfaceCursor];
#endif
  return 1e30;
}
void blendSurfacesThrough(inout vec4 result, float distance) {
#ifdef HYBRID_PPLL
  while (surfaceCursor < surfaceCount && surfaceDistances[surfaceCursor] <= distance) {
    blendMaterial(result, surfaceMaterials[surfaceCursor]);
    ++surfaceCursor;
  }
#endif
}
vec4 surfaceOnly() {
  vec4 result = vec4(0);
  blendSurfacesThrough(result, 1e30);
  return finishedComposite(result);
}

// Outward-rounded binary32 enclosures. A doubtful predicate returns -2 rather
// than guessing a contour branch. Exact CPU queries can resolve that result.
float up(float x) {
  // Widen through the normal range: graphics hardware may flush subnormals.
  if (abs(x) < 1.17549435e-38) return 1.17549435e-38;
  uint bits = floatBitsToUint(x);
  return uintBitsToFloat(x > 0.0 ? bits + 1u : bits - 1u);
}
float down(float x) { return -up(-x); }
vec2 intervalAdd(vec2 a, vec2 b) {
  if (a == vec2(0)) return b;
  if (b == vec2(0)) return a;
  return vec2(down(a.x + b.x), up(a.y + b.y));
}
vec2 intervalLerp(vec2 a, vec2 b, float t) {
  if (t == 0.0 || (a == b && a.x == a.y)) return a;
  if (t == 1.0) return b;
  vec2 difference = vec2(down(b.x - a.y), up(b.y - a.x));
  return intervalAdd(a, vec2(down(difference.x*t), up(difference.y*t)));
}
vec2 tensorBounds(float v[8], vec3 q) {
  vec2 a = intervalLerp(vec2(v[0]), vec2(v[1]), q.x);
  vec2 b = intervalLerp(vec2(v[2]), vec2(v[3]), q.x);
  vec2 c = intervalLerp(vec2(v[4]), vec2(v[5]), q.x);
  vec2 d = intervalLerp(vec2(v[6]), vec2(v[7]), q.x);
  return intervalLerp(intervalLerp(a, b, q.y), intervalLerp(c, d, q.y), q.z);
}
int intervalOrder(vec2 a, vec2 b) {
  if (a.y < b.x) return -1;
  if (a.x > b.y) return 1;
  return a.x == a.y && a == b ? 0 : 2;
}
#ifdef GL_ARB_gpu_shader_fp64
// Refine only predicates binary32 could not certify. These are still outward
// intervals, not an epsilon or an assumption that double precision is exact.
double up64(double x) {
  if (abs(x) < 2.2250738585072014e-308LF) return 2.2250738585072014e-308LF;
  uvec2 bits = unpackDouble2x32(x);
  if (x > 0.0LF) {
    bits.x += 1u;
    if (bits.x == 0u) bits.y += 1u;
  } else {
    if (bits.x == 0u) bits.y -= 1u;
    bits.x -= 1u;
  }
  return packDouble2x32(bits);
}
double down64(double x) { return -up64(-x); }
dvec2 lerp64(dvec2 a, dvec2 b, double t) {
  if (t == 0.0LF || (a == b && a.x == a.y)) return a;
  if (t == 1.0LF) return b;
  dvec2 difference = dvec2(down64(b.x - a.y), up64(b.y - a.x));
  dvec2 product = dvec2(down64(difference.x*t), up64(difference.y*t));
  if (a == dvec2(0)) return product;
  return dvec2(down64(a.x + product.x), up64(a.y + product.y));
}
dvec2 tensor64(float v[8], vec3 p) {
  dvec3 q = dvec3(p);
  dvec2 a = lerp64(dvec2(v[0]), dvec2(v[1]), q.x);
  dvec2 b = lerp64(dvec2(v[2]), dvec2(v[3]), q.x);
  dvec2 c = lerp64(dvec2(v[4]), dvec2(v[5]), q.x);
  dvec2 d = lerp64(dvec2(v[6]), dvec2(v[7]), q.x);
  return lerp64(lerp64(a, b, q.y), lerp64(c, d, q.y), q.z);
}
int order64(dvec2 a, dvec2 b) {
  if (a.y < b.x) return -1;
  if (a.x > b.y) return 1;
  return a.x == a.y && a == b ? 0 : 2;
}
dvec2 nativeDifference64(float a, float b) {
  // Binary32 operands have <=24 significand bits. With exponent gap <=28,
  // their difference needs <=53 bits (including a possible carry) and is exact
  // in binary64. Zero operands are exact too. No epsilon/equality guess.
  int ea = int((floatBitsToUint(a) >> 23) & 255u);
  int eb = int((floatBitsToUint(b) >> 23) & 255u);
  double d = double(b) - double(a);
  if (a == 0.0 || b == 0.0 || abs(ea - eb) <= 28) return dvec2(d);
  return dvec2(down64(d), up64(d));
}
#endif
int nativeAxisOrder(float v[8], int axis, vec3 p) {
  vec3 other = p;
  p[axis] = 0.0; other[axis] = 1.0;
  int order = intervalOrder(tensorBounds(v, p), tensorBounds(v, other));
  if (order != 2) return order;
  // Compare the derivative, not two separately rounded tensor values. Shared
  // terms cancel algebraically before interval arithmetic. Equal native edge
  // endpoints give an exact zero, including on faces fixed by earlier steps.
  int first = axis == 0 ? 1 : 0;
  int second = axis == 2 ? 1 : 2;
  vec2 delta[4];
  for (int i = 0; i < 4; ++i) {
    int corner = ((i & 1) << first) | ((i >> 1) << second);
    float a = v[corner], b = v[corner | (1 << axis)];
    // Every integer in [-2^24, 2^24] is representable in binary32. This
    // certifies the difference of bounded integer HU without widening it;
    // noninteger or larger inputs retain the general outward enclosure.
    bool exact = a == b || (abs(a) <= 8388608.0 && abs(b) <= 8388608.0 &&
                            a == trunc(a) && b == trunc(b));
    delta[i] = exact ? vec2(b - a) : vec2(down(b - a), up(b - a));
  }
  vec2 derivative = intervalLerp(intervalLerp(delta[0], delta[1], p[first]),
                                intervalLerp(delta[2], delta[3], p[first]), p[second]);
  vec2 transposed = intervalLerp(intervalLerp(delta[0], delta[2], p[second]),
                                intervalLerp(delta[1], delta[3], p[second]), p[first]);
  // Both orders enclose the same bilinear derivative; their intersection is
  // certified too, without privileging an axis order near cancellation.
  derivative = vec2(max(derivative.x, transposed.x), min(derivative.y, transposed.y));
  order = intervalOrder(vec2(0), derivative);
#ifdef GL_ARB_gpu_shader_fp64
  if (order == 2) {
    dvec2 refined[4];
    for (int i = 0; i < 4; ++i) {
      int corner = ((i & 1) << first) | ((i >> 1) << second);
      refined[i] = nativeDifference64(v[corner], v[corner | (1 << axis)]);
    }
    // A restricted face or a derivative independent of one coordinate is
    // linear. Certify dyadic cancellation, not just integer HU cancellation.
    int edge = -1, stride = 0;
    double t = 0.0LF;
    if (p[first] == 0.0 || p[first] == 1.0) {
      edge = int(p[first]); stride = 2; t = double(p[second]);
    } else if (p[second] == 0.0 || p[second] == 1.0) {
      edge = 2*int(p[second]); stride = 1; t = double(p[first]);
    } else if (refined[0] == refined[2] && refined[1] == refined[3]) {
      edge = 0; stride = 1; t = double(p[first]);
    } else if (refined[0] == refined[1] && refined[2] == refined[3]) {
      edge = 0; stride = 2; t = double(p[second]);
    }
    if (edge >= 0) {
      dvec2 a = refined[edge], b = refined[edge + stride];
      if (a.x == a.y && b.x == b.y &&
          double(float(a.x)) == a.x && double(float(b.x)) == b.x) {
        dvec2 difference = nativeDifference64(float(a.x), float(b.x));
        // If the coefficient is binary32 too, coefficient*t has <=48 bits:
        // the product and comparison below are exact, even for fractional HU.
        if (difference.x == difference.y && double(float(difference.x)) == difference.x &&
            difference.x*t == -a.x) return 0;
      }
    }
    dvec2 d = lerp64(lerp64(refined[0], refined[1], double(p[first])),
                     lerp64(refined[2], refined[3], double(p[first])), double(p[second]));
    order = order64(dvec2(0), d);
  }
#endif
  return order;
}
int nativeCorner(vec3 p) { return int(p.x) + 2*int(p.y) + 4*int(p.z); }
vec2 nativeContourSample(vec3 p, out vec3 gradient) {
  gradient = vec3(0);
  for (int axis = 0; axis < 3; ++axis) {
    uint bits = floatBitsToUint(p[axis]) & 0x7fffffffu;
    if (bits != 0u && bits < 0x00800000u) return vec2(0, -2);
  }
  if (any(lessThan(p, vec3(0))) || any(greaterThan(p, dimensions - 1.0))) return vec2(0, -1);
  ivec3 cell = min(ivec3(floor(p)), ivec3(dimensions) - 2);
  vec3 q = p - vec3(cell);
  for (int axis = 0; axis < 3; ++axis) {
    uint bits = floatBitsToUint(q[axis]) & 0x7fffffffu;
    if (bits != 0u && bits < 0x00800000u) return vec2(0, -2);
  }
  float v[8];
  for (int i = 0; i < 8; ++i)
    v[i] = texelFetch(densityTexture, cell + ivec3(i & 1, (i >> 1) & 1, (i >> 2) & 1), 0).r;
  float hu = mix(mix(mix(v[0], v[1], q.x), mix(v[2], v[3], q.x), q.y),
                 mix(mix(v[4], v[5], q.x), mix(v[6], v[7], q.x), q.y), q.z);
  gradient.x = mix(mix(v[1]-v[0], v[3]-v[2], q.y), mix(v[5]-v[4], v[7]-v[6], q.y), q.z);
  gradient.y = mix(mix(v[2]-v[0], v[3]-v[1], q.x), mix(v[6]-v[4], v[7]-v[5], q.x), q.z);
  gradient.z = mix(mix(v[4]-v[0], v[5]-v[1], q.x), mix(v[6]-v[2], v[7]-v[3], q.x), q.y);
  // No owner is asserted (-3). Identical effective material across all branches
  // permits compositing without any ownership decision, only when no focus or
  // query needs an ID. Local/inherited overrides still use their common table.
  if (nativeUniformMaterial && selectedBranch < 0 && !branchSelectionActive && queryMode == 0) return vec2(hu, -3);
  vec2 value = tensorBounds(v, q);
  if (q == round(q)) return vec2(hu, texelFetch(centerVertices, cell + ivec3(q), 0).r);
  bool constant = true;
  for (int i = 1; i < 8; ++i) constant = constant && v[i] == v[0];
  if (constant) return vec2(v[0], texelFetch(centerVertices, cell, 0).r);
  vec3 lower = q, upper = q;
  lower.x = 0.0; upper.x = 1.0;
  int order = nativeAxisOrder(v, 0, lower);
  if (order == 2) return vec2(hu, -2);
  if (order > 0) { vec3 swap = lower; lower = upper; upper = swap; }
  for (int axis = 1; axis < 3; ++axis) {
    vec3 other = lower;
    lower[axis] = 0.0; other[axis] = 1.0;
    order = nativeAxisOrder(v, axis, lower);
    if (order == 2) return vec2(hu, -2);
    if (order > 0) lower = other;
    other = upper;
    upper[axis] = 0.0; other[axis] = 1.0;
    order = nativeAxisOrder(v, axis, upper);
    if (order == 2) return vec2(hu, -2);
    if (order < 0) upper = other;
  }
  // Weber's lookup walks the branch decomposition, not the arbitrarily rooted
  // contour-node tree (which can have tens of thousands of levels in a CT).
  int a = int(texelFetch(centerVertices, cell + ivec3(lower), 0).r);
  int b = int(texelFetch(centerVertices, cell + ivec3(upper), 0).r);
#ifdef GL_ARB_gpu_shader_fp64
  bool refined = false;
  dvec2 preciseValue = dvec2(0);
#endif
  for (int step = 0; step < branchCount; ++step) {
    if (a < 0 || b < 0 || a >= branchCount || b >= branchCount) break;
    if (a == b) return vec2(hu, a);
    vec4 low = texelFetch(branchRecords, 2*a), high = texelFetch(branchRecords, 2*b);
    bool fromLow = low.y >= high.y;
    int branch = fromLow ? a : b;
    // .yz enclose the exact saddle height; .w owns that saddle node.
    vec4 saddle = texelFetch(branchRecords, 2*branch + 1);
    int side = intervalOrder(value, saddle.yz);
#ifdef GL_ARB_gpu_shader_fp64
    if (side == 2) {
      if (!refined) { preciseValue = tensor64(v, q); refined = true; }
      vec4 record = fromLow ? low : high;
      dvec2 height = dvec2(saddle.y);
      if (saddle.y != saddle.z) {
        height = dvec2(down64(double(saddle.y) + double(record.z)),
                       up64(double(saddle.y) + double(up(record.z))));
      }
      side = order64(preciseValue, height);
    }
#endif
    if (side == 0) return vec2(hu, saddle.w);
    if (fromLow) {
      if (side == -1) return vec2(hu, a);
      if (side != 1) break; // Uncertain: never guess across a saddle.
      a = int(low.x);
    } else {
      if (side == 1) return vec2(hu, b);
      if (side != -1) break;
      b = int(high.x);
    }
  }
  return vec2(hu, -2);
}
vec2 contourSample(vec3 p, out vec3 gradient) {
  return nativeContourSample(p, gradient);
}
vec2 contourSample(vec3 p) {
  vec3 gradient;
  return contourSample(p, gradient);
}
// VII.B: scale first, then blend exactly one most-influential tube. All table
// keys and replacement values have already received nested ancestor scalings.
vec3 cancellationValue(vec3 indexPosition, float hu, int branch) {
  if (!cancellationEnabled || branch < 0) return vec3(hu, 0, -1);
  vec4 zone = texelFetch(cancellationRecords, branch);
  float vin = zone.x*hu + zone.y;
  vec3 result = vec3(vin, 0, -1);
  vec3 patient = (voxelToPatient*vec4(indexPosition, 1)).xyz;
  for (int t = 0; t < int(zone.w); ++t) {
    vec4 header = texelFetch(cancellationRecords, int(zone.z) + t);
    int start = int(header.x), last = int(header.y) - 1;
    int lo = 0, hi = last;
    // Find bracketing scalar keys. IDs/offsets use discrete texelFetch.
    while (hi - lo > 1) {
      int mid = (lo + hi)/2;
      if (vin < texelFetch(cancellationRecords, start + 2*mid + 1).x) hi = mid;
      else lo = mid;
    }
    vec4 a = texelFetch(cancellationRecords, start + 2*lo);
    vec4 av = texelFetch(cancellationRecords, start + 2*lo + 1);
    vec4 b = texelFetch(cancellationRecords, start + 2*hi);
    vec4 bv = texelFetch(cancellationRecords, start + 2*hi + 1);
    float u = clamp((vin - av.x)/(bv.x - av.x), 0.0, 1.0);
    vec4 point = mix(a, b, u);
    if (point.w <= 0.0) continue;
    float weight = clamp(header.z*(1.0 - length(patient - point.xyz)/point.w), 0.0, 1.0);
    if (weight > result.y)
      result = vec3(mix(vin, mix(av.y, bv.y, u), weight), weight, header.w);
  }
  return result;
}
vec4 nodeMaterial(float value) {
  if (!hasNodeTransfer) return vec4(nodeYellow, 0.25);
  float normalized = clamp((value - windowCenter) / max(windowWidth, 1.0) + 0.5, 0.0, 1.0);
  float count = float(textureSize(nodeTransferTexture, 0));
  return texture(nodeTransferTexture, (normalized * (count - 1.0) + 0.5) / count);
}
vec4 optical(float value, int branch) {
  float normalized = clamp((value - windowCenter) / max(windowWidth, 1e-12) + 0.5, 0.0, 1.0);
  int offset = branch < 0 ? -1 : int(texelFetch(branchRecords, 2 * branch + 1).x);
  if (offset < 0) {
    float count = float(textureSize(transferTexture, 0));
    return texture(transferTexture, (normalized * (count - 1.0) + 0.5) / count);
  }
  vec4 domain = texelFetch(branchTables, offset - 1);
  if (domain.z > 0.0)
    normalized = clamp((value - domain.x) / domain.y + 0.5, 0.0, 1.0);
  float index = normalized * 511.0;
  int a = int(floor(index)), b = min(a + 1, 511);
  return mix(texelFetch(branchTables, offset + a), texelFetch(branchTables, offset + b), fract(index));
}

float intensity(vec3 p) {
  float value = sliceAnalysisField ? texture(densityTexture, p).r : texture(renderTexture, p).r;
  return clamp((value - windowCenter) /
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
  return 1.0;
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
  if (!topologyEnabled || branch < 0 || branch >= branchCount) return false;
  if (branchSelectionActive) return texelFetch(branchSelection, branch).r != 0u;
  return selectedBranch >= 0 && int(texelFetch(branchRecords, 2 * branch).w) == selectedBranch;
}
bool selectionActive() {
  return hasSelection || (topologyEnabled && (selectedBranch >= 0 || branchSelectionActive));
}
bool selectedAt(vec3 p, int branch) {
  return focus(branch) || (hasSelection && texture(maskTexture, p).r * 255.0 > 1.5);
}
vec4 attenuateContext(vec4 m) {
  m.a *= contextOpacity;
  if (desaturateContext)
    m.rgb = mix(m.rgb, vec3(dot(m.rgb, vec3(0.2126, 0.7152, 0.0722))), nodeHighlight ? 1.0 : 0.8);
  return m;
}
// Shared by primary rays, focus prepass and secondary light rays.
vec4 materialAt(vec3 p, out int branch, out vec3 gradient) {
  gradient = vec3(0);
  branch = -1;
  if (any(lessThan(p, vec3(0))) || any(greaterThan(p, vec3(1))))
    return vec4(0);
  vec2 scalarSample = topologyEnabled ? contourSample(p * dimensions - 0.5, gradient) : vec2(0, -1);
  branch = int(scalarSample.y);
  if (branch == -2) return vec4(1, 0, 1, 0);
  float weight = branch == -3 ? 1.0 : domainCoverage(p, branch);
  float mask = round(texture(maskTexture, p).r * 255.0);
  // Context is display-only: no graph owner, ROI, pick or scalar sweep.
  if (coloredOnly && anatomicalContextEnabled && mask < 0.5 && weight <= 0.0 && queryMode == 0)
    return vec4(0);
  if (anatomicalContextEnabled && mask < 0.5 && weight <= 0.0 && queryMode == 0) {
    float context = texture(anatomicalContextTexture, p).r;
    vec4 m = vec4(liverContextColor, context * anatomicalContextExtinction);
    return selectionActive() ? attenuateContext(m) : m;
  }
  if (weight <= 0.0 || (sublevelOnly && (mask < 0.5 || texture(scalarTexture, p).r > threshold)))
    return vec4(0);
  // Classification (branch) used the analysis field; display the acquired HU.
  // Frozen cancellation tubes keep transforming the field value they were built on.
  float displayValue = !topologyEnabled ? texture(renderTexture, p).r
      : separateRenderField && !cancellationEnabled ? texture(renderTexture, p).r
      : cancellationValue(p*dimensions - 0.5, scalarSample.x, branch).x;
  vec4 m = optical(displayValue, branch == -3 ? 0 : branch);
  uint group = hasDiscreteMaterials ? texelFetch(discreteGroups,
      clamp(ivec3(p * dimensions), ivec3(0), ivec3(dimensions) - 1), 0).r : 0u;
  if (group != 0u) {
    m = texelFetch(discreteMaterials, int(group - 1u));
    float x = clamp((displayValue - windowCenter) / max(windowWidth, 1e-12) + 0.5, 0.0, 1.0);
    m.a *= mix(0.20, 1.0, x);
  }
  if (anatomicalContextAvailable) {
    m.rgb = tumorColor;
    m.a = max(m.a, 0.12);
  }
  if (nodeHighlight && selectedAt(p, branch)) {
    m = nodeMaterial(displayValue);
  } else if (!nodeHighlight) {
    if (focus(branch)) m.rgb = mix(m.rgb, gold, 0.7);
    if (hasSelection && tintVolumeSelection && mask > 1.5 && group == 0u) {
      m.rgb = gold;
      m.a = max(m.a, 0.25);
    }
  }
  if (showBand && mask > 0.5 &&
      abs((topologyEnabled ? displayValue : texture(scalarTexture, p).r) - threshold) <= bandWidth) {
    m.rgb = gold; m.a = max(m.a, 0.25);
  }
  // Apply last: a scalar-band overlay must not resurrect isolated context.
  // User-coloured regions (persistent material or a branch with its own TF) keep
  // their appearance in an attenuated context; isolation (opacity 0) still hides them.
  bool userColoured = group != 0u ||
      (topologyEnabled && branch >= 0 && branch < branchCount && texelFetch(branchRecords, 2 * branch + 1).x >= 0.0);
  bool selectedHere = selectionActive() && selectedAt(p, branch);
  if (coloredOnly && !userColoured && !selectedHere) return vec4(0);
  if (selectionActive() && !selectedHere && !(userColoured && (contextOpacity > 0.0 || coloredOnly)))
    m = attenuateContext(m);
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
    vec4 material = materialAt(q, branch, gradient);
    if (branch == -2) return 0.0; // Uncertified secondary material is conservatively opaque.
    tau += material.a * max(opacity, 0.0) * ds;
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
      vec4 material = materialAt(q, branch, gradient);
      if (branch == -2) { tau = 1e20; break; }
      tau += material.a * max(opacity, 0.0) * ds;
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
    float hu = (texture(renderTexture, p + offset).r -
                texture(renderTexture, p - offset).r) /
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
vec4 segmentationGuideAt(vec3 p) {
  if (!segmentationGuideEnabled) return vec4(0);
  int label = int(round(texture(segmentationTexture, p).r * 255.0));
  if (label < 1 || label > 6) return vec4(0);
  return vec4(segmentationColors[label], segmentationVisible[label] ? segmentationOpacity : 0.0);
}
void main() {
  vec2 screenUv = (queryMode == 1 || queryMode == 3) ? pickUv.xy : uv;
  // Query misses must never return display background interpreted as an ID.
  vec4 empty = queryMode == 3 ? vec4(-1, 0, 1, 0) : queryMode == 1 ? vec4(0) : vec4(background, 1);
  if (queryMode == 2) {
    vec2 scalarSample = contourSample(queryPosition);
    color = vec4(scalarSample.y + 1.0, scalarSample.x, 0, 1);
    return;
  }
  if (queryMode == 5) {
    vec2 s = contourSample(queryPosition);
    color = vec4(cancellationValue(queryPosition, s.x, int(s.y)), s.y);
    return;
  }
  if (queryMode == 4) {
    int branch; vec3 gradient;
    vec4 material = materialAt((queryPosition + 0.5)/dimensions, branch, gradient);
    color = branch == -2 ? vec4(-1) : material;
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
      vec2 scalarSample = contourSample(t * dimensions - 0.5);
      int branch = int(scalarSample.y);
      color = vec4(branch == -2 ? -1.0 : branch < 0 ? 0.0 : texelFetch(branchRecords, 2 * branch).w + 1.0, 0, 0, 1);
      return;
    }
    float mask = round(texture(maskTexture, t).r * 255.0);
    vec3 c = vec3(intensity(t));
    if (referenceSlice) { color = vec4(c, 1); return; }
    bool included = !sublevelOnly || texture(scalarTexture, t).r <= threshold;
    if (sublevelOnly && mask < 0.5)
      c = background;
    if (sublevelOnly && mask > 0.5 && !included)
      c *= 0.22;
    if (anatomicalContextEnabled && texture(anatomicalContextTexture, t).r > 0.5)
      c = mix(c, liverContextColor, 0.65);
    // Native rectangular topology is not a segmentation overlay. Its reference
    // CT remains grayscale even when ownership of a continuous point is
    // uncertified; DVR/material queries still report that uncertainty.
    if (mask > 0.5 && included && !trilinearMode && !nodeHighlight)
      c = mix(c, anatomicalContextAvailable ? tumorColor : vec3(0.2, 0.8, 0.75),
              anatomicalContextAvailable ? 0.85 : sublevelOnly ? 0.7 : 0.22);
    int branch = -1;
    if (topologyEnabled) branch = int(contourSample(t * dimensions - 0.5).y);
    uint sliceGroup = hasDiscreteMaterials ? texelFetch(discreteGroups,
        clamp(ivec3(t * dimensions), ivec3(0), ivec3(dimensions) - 1), 0).r : 0u;
    if (nodeHighlight && included && selectedAt(t, branch)) {
      vec4 local = nodeMaterial(texture(renderTexture, t).r);
      c = mix(c, local.rgb, min(0.85, 3.4 * local.a));
    } else if (!nodeHighlight && ((mask > 1.5 && included) || focus(branch))) {
      c = mix(c, gold, 0.7);
    } else if (sliceGroup != 0u) {
      // A persistent branch colour (TTK region material) stays visible in the slice.
      c = mix(c, texelFetch(discreteMaterials, int(sliceGroup - 1u)).rgb, 0.6);
    } else if (branch >= 0 && branch < branchCount && texelFetch(branchRecords, 2 * branch + 1).x >= 0.0) {
      // A branch with its own TF keeps that colour while another branch is selected.
      vec4 own = optical(texture(renderTexture, t).r, branch);
      c = mix(c, own.rgb, min(0.85, 3.4 * own.a));
    }
    if (showBand && mask > 0.5 &&
        abs(texture(scalarTexture, t).r - threshold) <= bandWidth)
      c = mix(c, gold, 0.6);
    vec4 guide = segmentationGuideAt(t);
    color = vec4(mix(c, guide.rgb, guide.a), 1);
    return;
  }
  vec4 nearPoint = inverseView * vec4(screenUv * 2.0 - 1.0, -1, 1);
  vec4 farPoint = inverseView * vec4(screenUv * 2.0 - 1.0, 1, 1);
  vec3 a = (sceneToVoxel * vec4(nearPoint.xyz / nearPoint.w, 1)).xyz;
  vec3 b = (sceneToVoxel * vec4(farPoint.xyz / farPoint.w, 1)).xyz;
  vec3 direction = normalize(b - a);
  if (!loadSurfaces(screenUv, a, direction)) {
    color = vec4(1, 0, 1, 1);
    return;
  }
  if (opacity <= 0.0 || (hybridEnabled && !hybridVolume)) {
    color = hybridEnabled ? surfaceOnly() : empty;
    return;
  }
  // Topological rays stop at native sample bounds; ordinary DVR covers voxels.
  vec3 boxLow = trilinearMode && topologyEnabled ? vec3(0) : vec3(-0.5);
  vec3 boxHigh = trilinearMode && topologyEnabled ? dimensions - 1.0 : dimensions - 0.5;
  // Slab intersection handles rays parallel to a box face explicitly.
  float entry = 0.0, exit = 1e20;
  for (int axis = 0; axis < 3; ++axis) {
    if (abs(direction[axis]) < 1e-7) {
      if (a[axis] < boxLow[axis] || a[axis] > boxHigh[axis]) {
        color = hybridEnabled ? surfaceOnly() : empty;
        return;
      }
    } else {
      float t0 = (boxLow[axis] - a[axis]) / direction[axis];
      float t1 = (boxHigh[axis] - a[axis]) / direction[axis];
      entry = max(entry, min(t0, t1));
      exit = min(exit, max(t0, t1));
    }
  }
  if (exit <= entry) {
    color = hybridEnabled ? surfaceOnly() : empty;
    return;
  }
  float mmPerVoxel = length(mat3(voxelToPatient) * direction);
  // Physical spacing prevents thick-slice directions from taking large steps.
  float stepSize = max(sampleStepMm / mmPerVoxel, (exit - entry) / 4096.0);
  if (trilinearMode && topologyEnabled && (exit - entry)*mmPerVoxel > 4096.0*sampleStepMm) {
    color = queryMode == 1 ? vec4(-1, 0, 0, 1) : queryMode == 3 ? vec4(-2, 0, 1, 0) : vec4(1, 0, 1, 1);
    return; // No silent native-ray step coarsening to fit a shader loop budget.
  }
  // Stable per-pixel phase: sample inside every complete/partial segment.
  // No frame seed, so the image does not flicker while stationary.
  float phase =
      jitter ? fract(52.9829189 *
                     fract(dot((queryMode == 1 || queryMode == 3) ? pickPixel.xy : gl_FragCoord.xy, vec2(0.06711056, 0.00583715))))
             : 0.5;
  vec3 viewDirection = -normalize(mat3(voxelToPatient) * direction);
  float foregroundScale = 1.0, focusDistance = exit + 1.0;
  if (revealFocus && selectionActive()) {
    float tau = 0.0;
    // Solve exp(-scale * tau) >= desired transmittance, retaining the
    // largest foreground extinction satisfying the constraint on this ray.
    for (int i = 0; i < 4096; ++i) {
      float start = entry + float(i) * stepSize;
      if (start >= exit) break;
      float ds = min(stepSize, exit - start);
      float distance = start + phase * ds;
      int branch; vec3 gradient;
      vec3 p = (a + direction * distance + 0.5) / dimensions;
      vec4 m = materialAt(p, branch, gradient);
      if (selectedAt(p, branch) && (focusAtMaskEntry || m.a > 0.0)) {
        focusDistance = distance;
        foregroundScale = min(1.0, -log(focusTransmittance) / max(tau, 1e-8));
        break;
      }
      tau += m.a * max(opacity, 0.0) * mmPerVoxel * ds;
    }
  }
  float firstFocusTransmission = -1.0;
  vec4 result = vec4(0);
  blendSurfacesThrough(result, entry);
#ifdef HYBRID_PPLL
  int stepIndex = 0;
  float segmentStart = entry;
  // Each iteration advances either a DVR boundary or a surface event, so
  // 4096 volume intervals plus 128 mesh crossings bound the complete traversal.
  for (int event = 0; event < 4224; ++event) {
    if (segmentStart >= exit || result.a > 0.995) break;
    float segmentEnd = min(entry + float(stepIndex + 1) * stepSize, exit);
    float partEnd = min(segmentEnd, max(segmentStart, nextSurfaceDistance()));
    float segmentLength = partEnd - segmentStart;
    if (segmentLength <= 0.0) {
      blendSurfacesThrough(result, partEnd);
      if (partEnd >= segmentEnd) ++stepIndex;
      segmentStart = partEnd;
      continue;
    }
#else
  for (int i = 0; i < 4096; ++i) {
    float segmentStart = entry + float(i) * stepSize;
    if (segmentStart >= exit || (queryMode != 3 && result.a > 0.995))
      break;
    float segmentLength = min(stepSize, exit - segmentStart);
#endif
    float distance = segmentStart + phase * segmentLength;
    vec3 t = (a + direction * distance + 0.5) / dimensions;
    vec3 plGradient; int branch;
    vec4 classified = materialAt(t, branch, plGradient);
    if (branch == -2) {
      color = queryMode == 1 ? vec4(-1, 0, 0, 1) : queryMode == 3 ? vec4(-2, 0, 1, 0) : vec4(1, 0, 1, 1);
      return; // Visible uncertainty, never an invented owner or a PL fallback.
    }
    vec3 c = classified.rgb;
    vec4 guide = segmentationGuideAt(t);
    c = mix(c, guide.rgb, guide.a);
    if (linearCompositing) c = linearColor(c);
    // An independent display material, never used by picking or classification.
    float extinction = max(classified.a, guide.a * 0.08);
    if (queryMode == 3 && focusAtMaskEntry && firstFocusTransmission < 0.0 && selectedAt(t, branch))
      firstFocusTransmission = 1.0 - result.a;
    if (extinction <= 0.0) {
#ifdef HYBRID_PPLL
      blendSurfacesThrough(result, partEnd);
      if (partEnd >= segmentEnd) ++stepIndex;
      segmentStart = partEnd;
#endif
      continue;
    }
    if (distance < focusDistance) extinction *= foregroundScale;
    if (extinction > 0.0 && selectedAt(t, branch) && firstFocusTransmission < 0.0)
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
    blendMaterial(result, vec4(c, alpha));
#ifdef HYBRID_PPLL
    blendSurfacesThrough(result, partEnd);
    if (partEnd >= segmentEnd) ++stepIndex;
    segmentStart = partEnd;
#endif
  }
  blendSurfacesThrough(result, 1e30);
  color = queryMode == 3 ? vec4(firstFocusTransmission, result.a, foregroundScale, firstFocusTransmission >= 0.0 ? 1.0 : 0.0) :
          queryMode == 1 ? vec4(0) : finishedComposite(result);
}
