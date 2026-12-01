#include "topology/graphics/VolumeRenderer.hpp"
#include "topology/graphics/Window.hpp"
#include "VolumePerformance.hpp"
#include "TrilinearGpuTests.hpp"
#include <cmath>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>

using namespace topology;
namespace {
constexpr int imageSize = 256;
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
std::vector<glm::vec3> image(VolumeRenderer &renderer, const Camera &camera,
                             const VolumeRenderSettings &settings,
                             int slice = -1, float opacity = 0.35f) {
  renderer.draw({0, 0, imageSize, imageSize}, camera, 40, 400, opacity, 40, 1,
                false, slice, false, settings);
  std::vector<glm::vec3> pixels(imageSize * imageSize);
  glReadPixels(0, 0, imageSize, imageSize, GL_RGB, GL_FLOAT, pixels.data());
  require(glGetError() == GL_NO_ERROR, "OpenGL quality rendering error");
  return pixels;
}
float difference(const std::vector<glm::vec3> &a,
                 const std::vector<glm::vec3> &b) {
  float sum = 0;
  for (std::size_t i = 0; i < a.size(); ++i)
    sum += glm::length(a[i] - b[i]);
  return sum / a.size();
}
void saveImage(const std::string &path, const std::vector<glm::vec3> &pixels) {
  std::ofstream file(path, std::ios::binary);
  file << "P6\n" << imageSize << ' ' << imageSize << "\n255\n";
  for (int y = imageSize - 1; y >= 0; --y)
    for (int x = 0; x < imageSize; ++x)
      for (int c = 0; c < 3; ++c)
        file.put(static_cast<unsigned char>(
            glm::clamp(pixels[y * imageSize + x][c], 0.f, 1.f) * 255));
  require(file.good(), "Cannot write comparison image");
}
void segmentationGuideTests(VolumeRenderer &renderer) {
  OrganVolume v;
  v.dimensions = {5, 5, 5};
  v.density.assign(125, 40);
  v.mask.assign(125, 1);
  v.count = 125;
  v.setField(ScalarField::Hounsfield);
  MedicalVolume source;
  source.dimensions = v.dimensions; source.density = v.density;
  const auto tree = trilinearProductionTree(source);
  const TrilinearExploration exploration(tree, source);
  const BranchTransfer transfer(exploration.hierarchy);
  renderer.upload(v);
  renderer.topology(tree, exploration, transfer);
  renderer.transferFunction(TransferFunction::softTissue());
  const auto owner = renderer.classify({2, 2, 2});
  Camera camera;
  VolumeRenderSettings plain{false, false, false, .5f};
  const auto original = image(renderer, camera, plain, 2);
  const auto originalVolume = image(renderer, camera, plain);
  const auto picked = renderer.pick({.5f, .5f}, {0, 0, imageSize, imageSize},
                                    camera, 40, 400, 1, 2, plain);
  const auto material = renderer.materialGpu({2, 2, 2}, 40, 400);
  renderer.segmentationLabels(std::vector<uint8_t>(125, 2));
  SegmentationGuide guide;
  guide.enabled = true;
  guide.opacity = 1;
  renderer.segmentationGuide(guide);
  const auto tinted = image(renderer, camera, plain, 2);
  require(difference(original, tinted) > .05f, "Dataset guide did not tint CT slice");
  require(difference(originalVolume, image(renderer, camera, plain)) > .001f,
          "Dataset guide did not tint DVR");
  const auto center = tinted[128 * imageSize + 128];
  require(glm::length(center - guide.colors[2]) < .01f, "Guide label color mismatch");
  require(renderer.classify({2, 2, 2}) == owner && v.density == v.scalar && v.mask[0] == 1,
          "Dataset guide changed HU or topology ownership");
  require(renderer.pick({.5f, .5f}, {0, 0, imageSize, imageSize}, camera, 40, 400, 1, 2, plain) == picked &&
              renderer.materialGpu({2, 2, 2}, 40, 400) == material,
          "Dataset guide changed picking or branch material queries");
  guide.volume = false;
  renderer.segmentationGuide(guide);
  require(difference(originalVolume, image(renderer, camera, plain)) == 0,
          "Slice-only guide changed DVR");
  guide.volume = true;
  guide.slice = false;
  renderer.segmentationGuide(guide);
  require(difference(original, image(renderer, camera, plain, 2)) == 0,
          "Volume-only guide changed slice");
  guide.slice = true;
  std::vector<uint8_t> labels(125);
  for (unsigned i = 0; i < labels.size(); ++i) labels[i] = v.coordinates(i).x < 2 ? 1 : 2;
  renderer.segmentationLabels(labels);
  renderer.segmentationGuide(guide);
  const auto distinct = image(renderer, camera, plain, 2);
  require(glm::length(distinct[128 * imageSize + 32] - guide.colors[1]) < .01f &&
              glm::length(distinct[128 * imageSize + 224] - guide.colors[2]) < .01f,
          "Native label guide lost spatial alignment or distinct structure colors");
  renderer.segmentationLabels(std::vector<uint8_t>(125, 2));
  guide.visible[2] = false;
  renderer.segmentationGuide(guide);
  require(difference(original, image(renderer, camera, plain, 2)) == 0,
          "Hidden label still tinted CT slice");
  guide.visible[2] = true;
  guide.opacity = 0;
  renderer.segmentationGuide(guide);
  require(difference(originalVolume, image(renderer, camera, plain)) == 0,
          "Zero guide opacity changed DVR");
  guide.enabled = false;
  renderer.segmentationGuide(guide);
  require(difference(original, image(renderer, camera, plain, 2)) == 0,
          "Disabling guide did not restore native slice");
  renderer.segmentationLabels({});
  guide.enabled = true;
  guide.opacity = 1;
  renderer.segmentationGuide(guide);
  require(difference(original, image(renderer, camera, plain, 2)) == 0,
          "Empty guide retained labels from previous volume");
  guide.enabled = false;
  renderer.segmentationGuide(guide);
  bool rejected = false;
  try { renderer.segmentationLabels({1, 2}); }
  catch (const std::invalid_argument &) { rejected = true; }
  require(rejected, "Misaligned segmentation labels accepted");
}
void discreteMaterialTests(VolumeRenderer &renderer) {
  OrganVolume v;
  v.dimensions = {18, 16, 16};
  v.count = 18 * 16 * 16;
  v.density.assign(v.count, 40.f);
  v.mask.assign(v.count, 1);
  std::vector<unsigned> owners(v.count), third;
  for (unsigned i = 0; i < v.count; ++i) {
    const int x = v.coordinates(i).x;
    if (x < 6) owners[i] = 1;
    else if (x >= 12) owners[i] = 2;
    else third.push_back(i);
  }
  renderer.upload(v);
  renderer.segmentationGuide({});
  Camera camera; camera.yaw = camera.pitch = 0;
  VolumeRenderSettings settings{false, false, false, .5f};
  settings.desaturateContext = false;
  renderer.discreteMaterials(owners, {{1, 0, 0, 1}, {0, 0, 1, 1}});
  const auto original = image(renderer, camera, settings, -1, 1);
  unsigned red = 0, blue = 0;
  for (const auto &pixel : original) {
    red += pixel.r > .5f && pixel.b < .1f;
    blue += pixel.b > .5f && pixel.r < .1f;
  }
  require(red > 100 && blue > 100, "Both categorical materials must appear with identical original HU");
  std::vector<unsigned> first;
  for (unsigned i = 0; i < owners.size(); ++i) if (owners[i] == 1) first.push_back(i);
  renderer.select(v, &first, true);
  require(image(renderer, camera, settings, -1, 1) == original,
          "Selecting an assigned PL region must not replace its material with the selection tint");
  renderer.select(v, &third, false);
  require(image(renderer, camera, settings, -1, 1) == original,
          "Selecting a third support changed the original-context materials");
  // Attenuated context: user-coloured regions stay as assigned while another region is selected.
  settings.contextOpacity = .15f;
  require(image(renderer, camera, settings, -1, 1) == original,
          "Attenuating the context must not fade or desaturate user-coloured regions");
  settings.contextOpacity = 0;
  require(difference(image(renderer, camera, settings, -1, 1), original) > .05f,
          "Isolation did not remove unselected categorical context");
  settings.contextOpacity = 1;
  require(image(renderer, camera, settings, -1, 1) == original,
          "Restoring context changed either confirmed material");
  {
    // "Only colored branches": uncoloured supports vanish, coloured ones are unchanged.
    renderer.select(v, nullptr, false);
    TransferFunction grey;
    grey.points.fill({.6f, .6f, .6f, .8f});
    renderer.transferFunction(grey);
    const auto withContext = image(renderer, camera, settings, -1, 1);
    const auto greys = [](const std::vector<glm::vec3> &pixels) {
      unsigned n = 0;
      for (const auto &p : pixels) n += p.g > .2f && std::abs(p.r - p.g) < .05f && std::abs(p.b - p.g) < .05f;
      return n;
    };
    const auto colours = [](const std::vector<glm::vec3> &pixels) {
      unsigned n = 0;
      for (const auto &p : pixels) n += (p.r > .5f && p.b < .1f) || (p.b > .5f && p.r < .1f);
      return n;
    };
    require(greys(withContext) > 100, "The uncoloured support must be visible with its global TF");
    settings.coloredOnly = true;
    const auto onlyColoured = image(renderer, camera, settings, -1, 1);
    require(greys(onlyColoured) < 10, "Only colored branches still showed an uncoloured support");
    require(colours(onlyColoured) * 10 >= colours(withContext) * 9, "Only colored branches hid a coloured support");
    renderer.select(v, &third, false);
    require(greys(image(renderer, camera, settings, -1, 1)) > 100,
            "The current selection must stay visible with only colored branches");
    settings.coloredOnly = false;
    renderer.select(v, nullptr, false);
    renderer.transferFunction(TransferFunction{});
  }
  renderer.discreteMaterials(owners, {{0, 1, 0, 1}, {0, 0, 1, 1}});
  const auto edited = image(renderer, camera, settings, -1, 1);
  unsigned preserved = 0, green = 0;
  for (unsigned i = 0; i < original.size(); ++i) {
    if (original[i].b > .5f && original[i].r < .1f && original[i] == edited[i]) ++preserved;
    green += edited[i].g > .5f && edited[i].r < .1f;
  }
  require(preserved > 100 && green > 100, "Editing material A changed material B or did not affect A");
  renderer.discreteMaterials({}, {});
}
void basinRevealTests(VolumeRenderer &renderer) {
  // Full-width foreground and rear slabs, with a smaller mask between them.
  OrganVolume v;
  v.dimensions = {17, 13, 11};
  v.count = 17 * 13 * 11;
  v.density.assign(v.count, 40.f);
  v.mask.assign(v.count, 1);
  std::vector<unsigned> groups(v.count), focus;
  for (unsigned i = 0; i < v.count; ++i) {
    const auto p = v.coordinates(i);
    if (p.y < 4) groups[i] = 1;
    else if (p.y >= 9) groups[i] = 3;
    else if (p.y >= 5 && p.y <= 7 && p.x >= 6 && p.x <= 10 && p.z >= 3 && p.z <= 7) {
      groups[i] = 2;
      focus.push_back(i);
    }
  }
  renderer.upload(v);
  TransferFunction clear;
  clear.points.fill({0, 0, 0, 0});
  renderer.transferFunction(clear);
  const std::vector<glm::vec4> rows{{1, 0, 0, .75f}, {0, 1, 0, .4f}, {0, 0, 1, .3f}};
  renderer.discreteMaterials(groups, rows);
  renderer.select(v, &focus, false);
  Camera camera; camera.yaw = camera.pitch = 0;
  const Viewport vp{0, 0, imageSize, imageSize};
  VolumeRenderSettings normal{false, false, false, .5f};
  normal.focusAtMaskEntry = true;
  auto reveal = normal;
  reveal.revealFocus = true;
  reveal.focusTransmittance = .7f;
  const auto measure = [&](const auto &s, glm::vec2 uv = {.5f, .5f}) {
    return renderer.visibility(uv, vp, camera, 40, 400, 1, s);
  };
  const auto before = measure(normal), after = measure(reveal);
  std::cerr << "T before " << before.x << " alpha " << before.y << " scale " << before.z << " hit " << before.w
            << "; after " << after.x << " alpha " << after.y << " scale " << after.z << " hit " << after.w << '\n';
  require(before.w == 1 && before.x < .4f && after.w == 1 && std::abs(after.x - .7f) < 1e-4f,
          "Ray intervention did not reach the requested transmittance at the basin entry");
  require(std::abs((1 - before.y) / before.x - (1 - after.y) / after.x) < 1e-4f,
          "Ray intervention changed focus or rear extinction");
  const auto original = image(renderer, camera, normal, -1, 1);
  const auto revealed = image(renderer, camera, reveal, -1, 1);
  unsigned testedMisses = 0;
  for (const int x : {24, 44, 64, 192, 212, 232}) {
    const auto miss = measure(reveal, {(x + .5f) / imageSize, .5f});
    const auto i = (imageSize / 2) * imageSize + x;
    if (miss.w == 0 && original[i].r > .2f) {
      require(miss.z == 1 && original[i] == revealed[i], "A ray missing the basin lost foreground context");
      ++testedMisses;
    }
  }
  require(testedMisses > 0 && original != revealed && image(renderer, camera, normal, -1, 1) == original,
          "Fixture needs unchanged context rays and an immediate return to the original view");
  auto transparent = rows;
  transparent[1].w = 0;
  renderer.discreteMaterials(groups, transparent);
  const auto transparentEntry = measure(reveal);
  require(transparentEntry.w == 1 && std::abs(transparentEntry.x - .7f) < 1e-4f,
          "Zero material extinction must not move the first categorical focus sample");
}
void anatomicalContextTests(VolumeRenderer &renderer) {
  OrganVolume v;
  v.dimensions = {16, 16, 16};
  v.density.assign(4096, 40);
  v.scalar = v.density;
  v.mask.assign(4096, 0);
  v.contextMask.assign(4096, 1);
  for (int z = 5; z < 11; ++z) for (int y = 5; y < 11; ++y) for (int x = 5; x < 11; ++x) {
    const auto i = v.index({x, y, z});
    v.mask[i] = 1;
    v.contextMask[i] = 0;
    ++v.count;
  }
  renderer.upload(v);
  renderer.anatomicalContext(true, .05f);
  Camera camera; camera.yaw = camera.pitch = 0;
  VolumeRenderSettings plain{false, false, false, .5f};
  const auto slice = image(renderer, camera, plain, 8, 1);
  unsigned orange = 0, teal = 0;
  for (const auto &p : slice) {
    orange += p.r > p.g * 1.5f && p.r > .5f;
    teal += p.g > p.r * 1.3f && p.b > p.r * 1.3f;
  }
  require(orange > 100 && teal > 100, "Tumor and liver must have distinct slice colors");
  const auto together = image(renderer, camera, plain, -1, 1);
  renderer.anatomicalContext(false, .05f);
  const auto tumorOnly = image(renderer, camera, plain, -1, 1);
  require(difference(together, tumorOnly) > .01f,
          "Anatomical context toggle did not affect volume rendering");
  MedicalVolume source;
  source.dimensions = v.dimensions; source.density = v.density;
  const auto tree = trilinearProductionTree(source);
  const TrilinearExploration exploration(tree, source);
  const BranchTransfer transfer(exploration.hierarchy);
  renderer.topology(tree, exploration, transfer);
  const auto tumorOwner = renderer.classify({8, 8, 8});
  const auto liverOwner = renderer.classify({1, 1, 1});
  renderer.anatomicalContext(true, .05f);
  require(renderer.classify({8, 8, 8}) == tumorOwner && tumorOwner.x >= 0 &&
              renderer.classify({1, 1, 1}) == liverOwner && liverOwner.x >= 0,
          "Anatomical context must not change rectangular trilinear ownership");
  require(difference(image(renderer, camera, plain, -1, 1), tumorOnly) > .01f,
          "Liver context disappeared in contour-tree rendering");
  require(v.mask[0] == 0 && v.contextMask[0] == 1,
          "Rendering context must not modify tumor membership");
  renderer.selectBranch(int(tumorOwner.x));
  auto isolated = plain;
  isolated.contextOpacity = 0;
  const auto isolatedWithLiver = image(renderer, camera, isolated, -1, 1);
  renderer.anatomicalContext(false, .05f);
  require(difference(isolatedWithLiver, image(renderer, camera, isolated, -1, 1)) == 0,
          "Isolating a branch must also hide anatomical liver context");
  renderer.selectBranch(-1);
  renderer.anatomicalContext(true, .008f);
}
// Render the original HU, classify branches on the analysis field.
void renderFieldTests(VolumeRenderer &renderer) {
  OrganVolume v;
  v.dimensions = {16, 16, 16};
  v.density.assign(4096, 40);       // Analysis field: a mild bump.
  v.renderDensity.assign(4096, -1000); // Original HU: air around bright bone.
  v.mask.assign(4096, 1);
  v.count = 4096;
  for (int z = 5; z < 11; ++z) for (int y = 5; y < 11; ++y) for (int x = 5; x < 11; ++x) {
    v.density[v.index({x, y, z})] = 60;
    v.renderDensity[v.index({x, y, z})] = 1000;
  }
  v.scalar = v.density;
  renderer.upload(v);
  Camera camera; camera.yaw = camera.pitch = 0;
  VolumeRenderSettings plain{false, false, false, .5f};
  // Field contrast (40 vs 60 HU) is ~0.05 in the 400 HU window; original HU (-1000 vs 1000) saturates.
  const auto contrast = [&](const std::vector<glm::vec3> &pixels) {
    const auto luminance = [&](int x, int y) { return glm::dot(pixels[y * imageSize + x], glm::vec3(1.f / 3)); };
    return luminance(imageSize / 2, imageSize / 2) - luminance(10, 10);
  };
  require(contrast(image(renderer, camera, plain, 8, 1)) > .5f,
          "The slice must show the original HU (bright bone on dark air), not the flat analysis field");
  // Slice toggle: the same slice can show the analysis field (denoised) instead of the original HU.
  {
    auto denoised = plain;
    denoised.sliceAnalysisField = true;
    const auto field = image(renderer, camera, denoised, 8, 1);
    require(contrast(field) > .02f && contrast(field) < .15f,
            "The denoised slice must show the analysis field (40 vs 60 HU is a faint contrast), not the original HU");
    require(difference(field, image(renderer, camera, plain, 8, 1)) > .1f,
            "The two slice views must differ when the analysis field differs from the original HU");
    // Without a separate analysis field both views are identical.
    OrganVolume same = v;
    same.renderDensity.clear();
    renderer.upload(same);
    require(difference(image(renderer, camera, denoised, 8, 1), image(renderer, camera, plain, 8, 1)) < 1e-6f,
            "With no analysis field the denoised slice must equal the original slice");
    renderer.upload(v);
  }
  MedicalVolume source;
  source.dimensions = v.dimensions;
  source.density = v.density;
  const auto tree = trilinearProductionTree(source);
  const TrilinearExploration exploration(tree, source);
  const BranchTransfer transfer(exploration.hierarchy);
  renderer.topology(tree, exploration, transfer);
  const auto inside = renderer.classify({8, 8, 8}), outside = renderer.classify({1, 1, 1});
  require(inside.x >= 0 && outside.x >= 0 && inside.y == 60 && outside.y == 40,
          "Branch classification samples the analysis field (60/40), never the displayed HU (1000/-1000)");
  require(contrast(image(renderer, camera, plain, 8, 1)) > .5f,
          "Contour-tree rendering must also display the original HU");
}
// A branch with its own TF keeps its colour while another branch is selected
// (attenuated context); isolation still shows only the selection.
void customBranchTfTests(VolumeRenderer &renderer) {
  OrganVolume v;
  v.dimensions = {20, 12, 12};
  v.count = 20 * 12 * 12;
  v.density.assign(v.count, 0);
  for (int z = 3; z < 9; ++z) for (int y = 3; y < 9; ++y) {
    for (int x = 3; x < 9; ++x) v.density[v.index({x, y, z})] = 100;  // Root branch (global maximum).
    for (int x = 12; x < 18; ++x) v.density[v.index({x, y, z})] = 60; // Side branch.
  }
  v.scalar = v.density;
  v.mask.assign(v.count, 1);
  renderer.upload(v);
  MedicalVolume source;
  source.dimensions = v.dimensions;
  source.density = v.density;
  const auto tree = trilinearProductionTree(source);
  const TrilinearExploration exploration(tree, source);
  BranchTransfer transfer(exploration.hierarchy);
  renderer.topology(tree, exploration, transfer);
  const auto sideBranch = unsigned(renderer.classify({15, 6, 6}).x), rootBranch = unsigned(renderer.classify({6, 6, 6}).x);
  require(sideBranch != rootBranch, "The phantom must have a side branch");
  TransferFunction red;
  red.points.fill({1, 0, 0, .8f});
  transfer.overrides[sideBranch] = red;
  renderer.branchTransfer(exploration, transfer);
  Camera camera; camera.yaw = camera.pitch = 0;
  VolumeRenderSettings settings{false, false, false, .5f};
  const auto reds = [&](const std::vector<glm::vec3> &pixels) {
    unsigned n = 0;
    for (const auto &p : pixels) n += p.r > .4f && p.r > 2 * p.g && p.r > 2 * p.b;
    return n;
  };
  const unsigned before = reds(image(renderer, camera, settings, -1, 1));
  require(before > 100, "The custom red TF must be visible");
  renderer.selectBranch(int(rootBranch));
  settings.contextOpacity = .15f;
  require(reds(image(renderer, camera, settings, -1, 1)) * 10 >= before * 9,
          "Selecting another branch must not fade a branch with its own TF");
  settings.contextOpacity = 0;
  require(reds(image(renderer, camera, settings, -1, 1)) < before / 4, "Isolation must still hide unselected branches");
  settings.coloredOnly = true;
  require(reds(image(renderer, camera, settings, -1, 1)) * 10 >= before * 9,
          "Only colored branches must show a coloured branch even when another is selected");
  renderer.selectBranch(-1);
  {
    TransferFunction grey;
    grey.points.fill({.6f, .6f, .6f, .8f});
    renderer.transferFunction(grey);
    const auto greys = [](const std::vector<glm::vec3> &pixels) {
      unsigned n = 0;
      for (const auto &p : pixels) n += p.g > .2f && std::abs(p.r - p.g) < .05f && std::abs(p.b - p.g) < .05f;
      return n;
    };
    settings.contextOpacity = 1;
    settings.coloredOnly = false;
    const unsigned context = greys(image(renderer, camera, settings, -1, 1));
    require(context > 100, "The uncoloured root branch must be visible with its global TF");
    settings.coloredOnly = true;
    const auto only = image(renderer, camera, settings, -1, 1);
    require(greys(only) < context / 10, "Only colored branches still showed an uncoloured branch");
    require(reds(only) * 10 >= before * 9, "Only colored branches hid the coloured branch");
    renderer.transferFunction(TransferFunction{});
  }
}
void selectionTests(VolumeRenderer &renderer) {
  OrganVolume v;
  v.dimensions = {5, 9, 5};
  v.density.assign(225, 40);
  v.scalar = v.density;
  v.mask.resize(225);
  std::vector<unsigned> members;
  for (unsigned i = 0; i < v.mask.size(); ++i) {
    const int y = v.coordinates(i).y;
    v.mask[i] = y < 3 || y > 5;
    if (y > 5) members.push_back(i);
  }
  const auto nativeMask = v.mask;
  renderer.upload(v);
  TransferFunction tf;
  for (auto &point : tf.points) point = {.1f, .2f, 1.f, .8f};
  renderer.transferFunction(tf);
  Camera camera;
  camera.yaw = camera.pitch = 0;
  VolumeRenderSettings normal{false, false, false, .5f};
  auto focused = normal;
  focused.contextOpacity = .15f;
  focused.revealFocus = true;
  const auto original = image(renderer, camera, normal, -1, 1);
  require(difference(original, image(renderer, camera, focused, -1, 1)) == 0,
          "Focus controls must have no effect without a selection");
  renderer.select(v, &members);
  const auto blocked = image(renderer, camera, normal, -1, 1);
  auto reveal = normal;
  reveal.revealFocus = true;
  reveal.focusTransmittance = .8f;
  const auto revealed = image(renderer, camera, reveal, -1, 1);
  require(revealed[128 * imageSize + 128].g > blocked[128 * imageSize + 128].g + .1f,
          "Reveal must expose a rear mask ROI, not only topological branches");
  focused.revealFocus = false;
  const auto muted = image(renderer, camera, focused, -1, 1);
  require(difference(blocked, muted) > .001f,
          "Focus + context must visibly attenuate nonselected samples");
  focused.desaturateContext = false;
  require(difference(muted, image(renderer, camera, focused, -1, 1)) > .001f,
          "Context desaturation must be optional and visible");
  auto isolated = normal;
  isolated.contextOpacity = 0;
  const auto onlyROI = image(renderer, camera, isolated, -1, 1);
  renderer.draw({0, 0, imageSize, imageSize}, camera, 40, 400, 1, 40, 100,
                true, -1, false, isolated);
  std::vector<glm::vec3> bandImage(imageSize * imageSize);
  glReadPixels(0, 0, imageSize, imageSize, GL_RGB, GL_FLOAT, bandImage.data());
  require(difference(onlyROI, bandImage) == 0,
          "Scalar band must not resurrect context in isolation mode");
  require(difference(image(renderer, camera, normal, 2),
                     image(renderer, camera, isolated, 2)) == 0,
          "Selection display must retain native CT slice reference");
  renderer.select(v, nullptr);
  require(difference(original, image(renderer, camera, focused, -1, 1)) == 0 &&
              v.mask == nativeMask && v.scalar == v.density,
          "Clearing selection must restore context without modifying native data");
}
void qualityTests(VolumeRenderer &renderer) {
  OrganVolume volume;
  volume.dimensions = {16, 16, 12};
  volume.voxelToPatient[0][0] = volume.voxelToPatient[1][1] = 0.7f;
  volume.voxelToPatient[2][2] = 5;
  volume.density.assign(16 * 16 * 12, 40);
  volume.scalar = volume.density;
  volume.mask.assign(volume.density.size(), 1);
  Camera camera;
  camera.pitch = 1.1f;
  camera.distance = 3;
  TransferFunction tf;
  for (auto &point : tf.points)
    point = {0.8f, 0.7f, 0.6f, 0.08f};
  renderer.transferFunction(tf);
  renderer.upload(volume);
  VolumeRenderSettings plain{false, false, false, 0.5f};
  const auto uniform = image(renderer, camera, plain);
  auto varied = plain;
  varied.jitter = true;
  require(difference(uniform, image(renderer, camera, varied)) < 0.001f,
          "Jitter must preserve homogeneous path opacity, including final "
          "segments");
  varied.stepVoxels = 0.25f;
  require(difference(uniform, image(renderer, camera, varied)) < 0.001f,
          "Physical opacity must be stable under finer anisotropic sampling");
  require(difference(uniform, image(renderer, camera, varied.forInteraction())) <
              0.001f,
          "Interactive sampling must preserve homogeneous physical opacity");
  for (unsigned i = 0; i < volume.mask.size(); ++i) {
    const auto p =
        (glm::vec3(volume.coordinates(i)) - glm::vec3(7.5f, 7.5f, 5.5f)) /
        glm::vec3(6, 6, 4);
    volume.mask[i] = glm::dot(p, p) < 1;
    volume.density[i] = 40 + 100 * p.x;
  }
  volume.scalar = volume.density;
  const auto originalMask = volume.mask;
  const auto originalDensity = volume.density;
  renderer.upload(volume);
  const auto hard = image(renderer, camera, plain);
  varied = plain;
  varied.smoothMask = true;
  const auto smooth = image(renderer, camera, varied);
  require(difference(hard, smooth) > 0.001f,
          "Coverage control must soften boundaries");
  varied.shading = true;
  require(
      difference(smooth, image(renderer, camera, varied)) > 0.001f,
      "Physical gradient lighting must change nonuniform volume appearance");
  const auto lit = image(renderer, camera, varied);
  varied.shadows = true;
  const auto shadowed = image(renderer, camera, varied);
  require(difference(lit, shadowed) > 0.0001f,
          "Secondary rays must attenuate illumination");
  require(difference(shadowed, image(renderer, camera, varied)) == 0,
          "Secondary ray illumination must be deterministic");
  varied.shadowStrength = 0;
  require(difference(lit, image(renderer, camera, varied)) < 0.00001f,
          "Zero shadow strength must restore local lighting");
  varied.shadows = false;
  varied.smoothNormals = true;
  const auto smoothNormals = image(renderer, camera, varied);
  require(
      difference(lit, smoothNormals) > .0001f,
      "Smooth normals must change lighting without changing CT interpolation");
  varied.ambientOcclusion = true;
  const auto ao = image(renderer, camera, varied);
  require(difference(smoothNormals, ao) > .0001f,
          "Hemispherical sampling must affect ambient illumination");
  require(difference(ao, image(renderer, camera, varied)) == 0,
          "Ambient occlusion must be deterministic");
  varied.aoStrength = 0;
  require(difference(smoothNormals, image(renderer, camera, varied)) < .00001f,
          "Zero AO strength must restore unoccluded ambient illumination");
  varied.ambientOcclusion = false;
  varied.shading = false;
  varied.jitter = true;
  const auto jittered = image(renderer, camera, varied);
  require(difference(smooth, jittered) > 0.00001f,
          "Jitter must vary ray phases");
  require(difference(jittered, image(renderer, camera, varied)) == 0,
          "Stationary jitter must be deterministic");
  require(difference(image(renderer, camera, plain, 6),
                     image(renderer, camera, VolumeRenderSettings::anatomical(),
                           6)) == 0,
          "Quality controls must not change native CT slice");
  require(volume.mask == originalMask && volume.density == originalDensity,
          "Quality rendering must not mutate native data");
}
void visibilityTests(VolumeRenderer &renderer, const std::string &prefix) {
  OrganVolume v;
  v.dimensions = {5, 9, 5};
  v.mask.resize(225);
  v.density.resize(225);
  v.sourceIds.resize(225);
  std::iota(v.sourceIds.begin(), v.sourceIds.end(), 0);
  for (unsigned i = 0; i < v.mask.size(); ++i) {
    const int y = v.coordinates(i).y;
    v.mask[i] = 1;
    v.density[i] = y < 3 || y > 5 ? 40.f : -1000.f;
    v.count += v.mask[i];
  }
  v.setField(ScalarField::Hounsfield);
  const auto nativeMask = v.mask;
  const auto nativeHU = v.density;
  MedicalVolume source;
  source.dimensions = v.dimensions; source.density = v.density;
  const auto tree = trilinearProductionTree(source);
  const TrilinearExploration exploration(tree, source);
  const auto &b = exploration.hierarchy;
  const unsigned rear = b.owner(trilinearProductionSample(tree, {2, 7, 2}).region);
  const unsigned frontOwner = b.owner(trilinearProductionSample(tree, {2, 1, 2}).region);
  require(rear != frontOwner, "Visibility fixture needs distinct front/rear branches");
  renderer.upload(v);
  TransferFunction tf;
  for (auto &p : tf.points)
    p = {.8f, .7f, .6f, .8f};
  tf.points.front().a = 0; // Transparent valley, without masking the native box.
  renderer.transferFunction(tf);
  BranchTransfer colored(b);
  colored.overrides[rear] = tf;
  for (auto &p : colored.overrides[rear]->points)
    p = {.9f, .15f, .1f, .8f};
  renderer.topology(tree, exploration, colored);
  renderer.selectBranch(rear);
  Camera camera;
  camera.yaw = camera.pitch = 0;
  camera.distance = 5;
  VolumeRenderSettings settings{false, false, false, .5f};
  const Viewport vp{0, 0, 256, 256};
  const auto blocked =
      renderer.visibility({.5f, .5f}, vp, camera, 40, 400, 1, settings);
  const auto blockedImage = image(renderer, camera, settings);
  const auto classification = renderer.classify({2, 7, 2});
  auto anatomical = VolumeRenderSettings::anatomical();
  // Compare lighting at equal optical coverage and sampling: boundary
  // smoothing intentionally changes extinction, unlike illumination.
  anatomical.smoothMask = settings.smoothMask;
  anatomical.stepVoxels = settings.stepVoxels;
  anatomical.jitter = settings.jitter;
  image(renderer, camera, anatomical);
  require(
      renderer.classify({2, 7, 2}) == classification,
      "Anatomical appearance must not change trilinear scalar or branch ownership");
  const auto appearanceVisibility =
      renderer.visibility({.5f, .5f}, vp, camera, 40, 400, 1, anatomical);
  require(std::abs(appearanceVisibility.x - blocked.x) < .0001f,
          "Shading and linear color must not change visibility transmittance");
  auto lighting = settings;
  lighting.shading = true;
  const auto lit = image(renderer, camera, lighting);
  lighting.shadows = true;
  require(difference(lit, image(renderer, camera, lighting)) > .0001f,
          "Secondary light rays must use the trilinear classified material");
  require(blocked.w == 1 && blocked.x < .2f,
          "Foreground must occlude rear focus");
  settings.revealFocus = true;
  settings.focusTransmittance = .7f;
  const auto revealed =
      renderer.visibility({.5f, .5f}, vp, camera, 40, 400, 1, settings);
  if (!prefix.empty()) {
    saveImage(prefix + "-occluded.ppm", blockedImage);
    saveImage(prefix + "-revealed.ppm", image(renderer, camera, settings));
  }
  require(revealed.w == 1 && std::abs(revealed.x - .7f) < .0001f &&
              revealed.z < 1,
          "Foreground extinction must satisfy requested focus transmittance");
  settings.stepVoxels = .25f;
  const auto fine =
      renderer.visibility({.5f, .5f}, vp, camera, 40, 400, 1, settings);
  require(std::abs(fine.x - revealed.x) < .0001f,
          "Focus control must use integrated physical optical depth");
  glEnable(GL_SCISSOR_TEST);
  glScissor(3, 4, 5, 6);
  renderer.visibility({.5f, .5f}, vp, camera, 40, 400, 1, settings);
  GLint scissor[4];
  glGetIntegerv(GL_SCISSOR_BOX, scissor);
  require(glIsEnabled(GL_SCISSOR_TEST) && scissor[0] == 3 && scissor[1] == 4 &&
              scissor[2] == 5 && scissor[3] == 6,
          "Visibility queries must preserve scissor state");
  glDisable(GL_SCISSOR_TEST);
  require(renderer.pick({0, 0}, vp, camera, 40, 400, 1, -1, settings) == -1,
          "Ray missing volume must return no branch");
  require(renderer.pick({.5f, .5f}, vp, camera, 40, 400, 0, -1, settings) == -1,
          "Opacity zero must not pick a branch");
  // The front component has no foreground: preserve its original extinction.
  renderer.selectBranch(frontOwner);
  const auto front =
      renderer.visibility({.5f, .5f}, vp, camera, 40, 400, 1, settings);
  require(front.x == 1 && front.z == 1,
          "Unoccluded focus must not erase context");
  BranchTransfer transparent(b);
  transparent.overrides[rear] = tf;
  for (auto &p : transparent.overrides[rear]->points)
    p.a = 0;
  renderer.branchTransfer(exploration, transparent);
  renderer.selectBranch(rear);
  const auto absent =
      renderer.visibility({.5f, .5f}, vp, camera, 40, 400, 1, settings);
  require(absent.w == 0 && absent.z == 1,
          "Transparent focus must not trigger foreground removal");
  settings.shadows = true;
  const auto originalSlice = image(renderer, camera, VolumeRenderSettings{}, 2);
  require(difference(originalSlice, image(renderer, camera, settings, 2)) == 0,
          "Visibility and shadow controls must not modify native slice");
  require(v.mask == nativeMask && v.density == nativeHU,
          "Focus visibility must preserve source CT and segmentation");
  renderer.selectBranch(-1);
  require(renderer.visibility({.5f, .5f}, vp, camera, 40, 400, 1, settings).w ==
              0,
          "Visibility query requires an explicit focus");
}
void transferTests(VolumeRenderer &renderer) {
  OrganVolume volume;
  volume.dimensions = {8, 8, 8};
  volume.density.assign(512, 40);
  volume.scalar.assign(512, 40);
  volume.mask.assign(512, 1);
  renderer.upload(volume);
  Camera camera;
  camera.yaw = camera.pitch = 0;
  const auto pixel = [&](float opacity, bool band = false, int slice = -1,
                         const VolumeRenderSettings &settings =
                             VolumeRenderSettings{}) {
    renderer.draw({0, 0, 64, 64}, camera, 40, 400, opacity, 40, 1, band, slice,
                  false, settings);
    glm::vec3 rgb;
    glReadPixels(32, 32, 1, 1, GL_RGB, GL_FLOAT, &rgb.x);
    require(glGetError() == GL_NO_ERROR, "OpenGL transfer rendering error");
    return rgb;
  };
  const auto background = pixel(0);
  const auto originalSlice = pixel(1, false, 4);
  TransferFunction tf;
  for (auto &point : tf.points)
    point = {1, 0, 0, 0.2f};
  renderer.transferFunction(tf);
  const auto red = pixel(1);
  require(red.r > background.r + 0.3f && red.g < background.g,
          "GPU uses uploaded RGB/extinction LUT");
  const auto slice = pixel(1, false, 4);
  require(glm::length(slice - originalSlice) < 0.01f,
          "CT slice does not use DVR LUT");
  for (auto &point : tf.points)
    point.a = 0;
  renderer.transferFunction(tf);
  require(glm::length(pixel(1) - background) < 0.01f,
          "Zero extinction is transparent");
  const auto band = pixel(1, true);
  require(band.r > background.r + 0.3f && band.g > background.g + 0.2f,
          "Band reveals transparent HU");
  require(glm::length(pixel(0, true) - background) < 0.01f,
          "Band obeys global opacity zero");
  std::vector<unsigned> members;
  for (unsigned i = 0; i < 512; ++i)
    members.push_back(i);
  renderer.select(volume, &members);
  require(pixel(1).r > background.r + 0.3f, "ROI reveals transparent HU");
  require(glm::length(pixel(0) - background) < 0.01f,
          "ROI obeys global opacity zero");
  renderer.select(volume, nullptr);
  VolumeRenderSettings unlit{false, false, false, .5f};
  for (auto &point : tf.points)
    point = {1, 1, 1, .1f};
  renderer.transferFunction(tf);
  const auto white = pixel(1, false, -1, unlit);
  const float alpha = (white.r - background.r) / (1 - background.r);
  const glm::vec3 material(.5f, .3f, .2f);
  for (auto &point : tf.points)
    point = glm::vec4(material, .1f);
  renderer.transferFunction(tf);
  unlit.linearCompositing = true;
  const auto linear = pixel(1, false, -1, unlit);
  const auto decode = [](float c) {
    return c <= .04045f ? c / 12.92f : std::pow((c + .055f) / 1.055f, 2.4f);
  };
  const auto encode = [](float c) {
    return c <= .0031308f ? c * 12.92f
                         : 1.055f * std::pow(c, 1.f / 2.4f) - .055f;
  };
  for (int c = 0; c < 3; ++c)
    require(std::abs(linear[c] - encode(alpha * decode(material[c]) +
                                      (1 - alpha) * decode(background[c]))) <
                .006f,
            "Linear-light compositing must match the sRGB emission/absorption "
            "reference");
}

void appearanceComparison(VolumeRenderer &renderer, const std::string &directory,
                          const std::string &prefix) {
  const auto source = loadMedicalVolume(directory);
  renderer.upload(cropOrgan(source, 5, ScalarField::Hounsfield));
  renderer.transferFunction(TransferFunction{});
  Camera camera;
  camera.distance = 5;
  saveImage(prefix + "-unlit-hard.ppm",
            image(renderer, camera, {false, false, false, 0.5f}));
  saveImage(prefix + "-quality.ppm", image(renderer, camera, {}));
  VolumeRenderSettings shadows;
  shadows.shadows = true;
  saveImage(prefix + "-shadows.ppm", image(renderer, camera, shadows));
  renderer.transferFunction(TransferFunction::softTissue());
  saveImage(prefix + "-anatomical.ppm",
            image(renderer, camera, VolumeRenderSettings::anatomical(), -1, 1));
}
} // namespace

int main(int argc, char **argv) {
  Window window(true);
  VolumeRenderer renderer;
  if (argc == 4 && std::string(argv[1]) == "--benchmark") {
    topology::tests::benchmarkVolume(renderer, argv[2], std::stoi(argv[3]));
    return 0;
  }
  if (argc == 2 && std::string(argv[1]) == "--discrete-materials") {
    discreteMaterialTests(renderer);
    basinRevealTests(renderer);
    std::cout << "GPU categorical material and mask-entry visibility invariants passed\n";
    return 0;
  }
  segmentationGuideTests(renderer);
  anatomicalContextTests(renderer);
  renderFieldTests(renderer);
  customBranchTfTests(renderer);
  selectionTests(renderer);
  transferTests(renderer);
  qualityTests(renderer);
  visibilityTests(renderer, argc == 2 ? argv[1] : "");
  topology::tests::nativeTrilinearGpuTests(renderer);
  topology::tests::cancellationGpuTests(renderer);
  topology::tests::nativeBranchLookupTests(renderer);
  topology::tests::nativeRestrictedFaceTests(renderer);
  topology::tests::nativeSaddlePrecisionTests(renderer);
  // Optional same-data comparison, without graph computation or UI changes.
  if (argc == 3)
    appearanceComparison(renderer, argv[1], argv[2]);
  std::cout << "GPU transfer rendering invariants passed\n";
}
