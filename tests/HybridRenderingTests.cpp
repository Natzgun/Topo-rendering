#include "topology/graphics/VolumeRenderer.hpp"
#include "topology/graphics/Window.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>

using namespace topology;
namespace {
constexpr int size = 128;
const glm::vec3 background(.055f, .077f, .105f);
void require(bool condition, const char *message) {
  if (!condition) throw std::runtime_error(message);
}
void close(glm::vec3 actual, glm::vec3 expected, const char *message, float tolerance = .001f) {
  if (glm::length(actual - expected) > tolerance) {
    std::cerr << message << ": actual " << actual.x << ',' << actual.y << ',' << actual.z
              << " expected " << expected.x << ',' << expected.y << ',' << expected.z << '\n';
    throw std::runtime_error(message);
  }
}
void sheet(std::vector<LabelSurfaceVertex> &mesh, float y, unsigned label, float slope = 0) {
  const glm::vec3 corners[]{ {-5, y - 7*slope, -5}, {9, y + 7*slope, -5},
                            {9, y + 7*slope, 9}, {-5, y - 7*slope, 9} };
  for (int i : {0, 1, 2, 0, 2, 3}) mesh.push_back({corners[i], label});
}
glm::vec3 image(VolumeRenderer &renderer, const HybridSettings &hybrid,
                const Camera &camera, Viewport vp = {0, 0, size, size},
                float opacity = 1, int slice = -1, int dx = 0) {
  renderer.hybridSettings(hybrid);
  renderer.draw(vp, camera, 40, 400, opacity, 40, 1, false, slice, false,
                VolumeRenderSettings{false, false, false, .5f});
  glm::vec3 pixel;
  glReadPixels(vp.x + vp.width/2 + dx, vp.y + vp.height/2, 1, 1, GL_RGB, GL_FLOAT, &pixel);
  require(glGetError() == GL_NO_ERROR, "Hybrid OpenGL error");
  return pixel;
}
void blend(glm::vec4 &result, glm::vec3 color, float alpha) {
  result += (1-result.a)*glm::vec4(color*alpha, alpha);
}
}
int main() try {
  Window window(true);
  if (!HybridSurfaceRenderer::supported()) {
    std::cout << "SKIP: hybrid rendering requires OpenGL 4.3\n";
    return 77;
  }
  std::cout << "Hybrid renderer: " << glGetString(GL_RENDERER) << '\n';
  GLuint fbo, texture;
  glGenFramebuffers(1, &fbo); glBindFramebuffer(GL_FRAMEBUFFER, fbo);
  glGenTextures(1, &texture); glBindTexture(GL_TEXTURE_2D, texture);
  glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA32F, 192, 192, 0, GL_RGBA, GL_FLOAT, nullptr);
  glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, texture, 0);
  require(glCheckFramebufferStatus(GL_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE, "Test framebuffer failed");
  {
    VolumeRenderer renderer;
    OrganVolume volume;
    volume.dimensions = {5, 5, 5};
    volume.density.assign(125, 40); volume.mask.assign(125, 1);
    volume.sourceIds.resize(125); std::iota(volume.sourceIds.begin(), volume.sourceIds.end(), 0);
    volume.count = 125; volume.setField(ScalarField::Hounsfield);
    renderer.upload(volume);
    TransferFunction transfer;
    for (auto &point : transfer.points) point = {0, 1, 0, .2f};
    renderer.transferFunction(transfer);
    SegmentationGuide materials;
    materials.colors[1] = {1, 0, 0}; materials.colors[2] = {0, 0, 1};
    renderer.segmentationGuide(materials);
    Camera camera; camera.yaw = camera.pitch = 0; camera.distance = 5;
    HybridSettings hybrid; hybrid.enabled = true; hybrid.volume = false; hybrid.opacity = .5f;
    std::vector<LabelSurfaceVertex> mesh;
    sheet(mesh, 1, 1); sheet(mesh, 3, 2);
    renderer.hybridSurfaces(mesh);
    const auto expected = glm::vec3(.5f, 0, .25f) + .25f*background;
    close(image(renderer, hybrid, camera), expected, "Mesh depth order / alpha mismatch");
    require(renderer.hybridStats().overflow == 0 && renderer.hybridStats().longLists == 0,
            "Small scene must fit PPLL limits");
    std::rotate(mesh.begin(), mesh.begin()+6, mesh.end());
    renderer.hybridSurfaces(mesh);
    close(image(renderer, hybrid, camera), expected, "Draw order changed transparency");
    close(image(renderer, hybrid, camera, {17, 23, size, size}), expected, "Viewport origin changed PPLL addressing");
    close(image(renderer, hybrid, camera, {0, 0, size, size}, 0), expected, "Zero DVR opacity hid meshes");

    // More than one surface inside one DVR step, and crossing geometry.
    mesh.clear(); sheet(mesh, 1, 1); sheet(mesh, 1.001f, 2);
    renderer.hybridSurfaces(mesh);
    close(image(renderer, hybrid, camera), expected, "Close mesh fragments were skipped");
    mesh.clear(); sheet(mesh, 2, 1, .25f); sheet(mesh, 2, 2, -.25f);
    renderer.hybridSurfaces(mesh);
    close(image(renderer, hybrid, camera, {0, 0, size, size}, 1, -1, -15), expected,
          "Intersecting sheets: left depth order");
    close(image(renderer, hybrid, camera, {0, 0, size, size}, 1, -1, 15),
          glm::vec3(.25f, 0, .5f) + .25f*background, "Intersecting sheets: right depth order");

    // Analytic constant-extinction volume interleaved with two surfaces.
    mesh.clear(); sheet(mesh, 1, 1); sheet(mesh, 3, 2);
    renderer.hybridSurfaces(mesh);
    hybrid.volume = true;
    // Center pixel's ray has a tiny off-axis physical-length correction.
    const float tangent = std::tan(glm::radians(43.f)/2)/size;
    const float correction = std::sqrt(1 + 2*tangent*tangent);
    glm::vec4 reference(0);
    blend(reference, {0, 1, 0}, 1-std::exp(-.2f*1.5f*correction));
    blend(reference, {1, 0, 0}, .5f);
    blend(reference, {0, 1, 0}, 1-std::exp(-.2f*2.f*correction));
    blend(reference, {0, 0, 1}, .5f);
    blend(reference, {0, 1, 0}, 1-std::exp(-.2f*1.5f*correction));
    close(image(renderer, hybrid, camera), glm::vec3(reference)+(1-reference.a)*background,
          "Hybrid composition differs from analytic interleaving");
    HybridSettings off;
    const auto dvr = image(renderer, off, camera);
    hybrid.surfaces = false;
    close(image(renderer, hybrid, camera), dvr, "Empty capture changed DVR");
    hybrid.surfaces = true;
    close(image(renderer, hybrid, camera, {0, 0, size, size}, 1, 2),
          image(renderer, off, camera, {0, 0, size, size}, 1, 2), "Hybrid changed CT slices");

    const auto segmentation = volumeContourSegmentation(volume, ScalarField::Hounsfield, true);
    const ContourBranches branches(segmentation.graph);
    BranchTransfer local(branches);
    renderer.topology(segmentation, branches);
    const auto owner = renderer.classify({2, 2, 2});
    const auto before = image(renderer, hybrid, camera);
    for (auto &point : transfer.points) point = {1, 1, 0, .2f};
    for (auto &override : local.overrides) override = transfer;
    renderer.branchTransfer(segmentation, branches, local);
    require(glm::length(image(renderer, hybrid, camera)-before) > .01f,
            "Local branch transfer did not affect hybrid DVR");
    require(renderer.classify({2, 2, 2}) == owner, "Hybrid changed topological ownership");
    const auto picked = renderer.pick({.5f, .5f}, {0, 0, size, size}, camera, 40, 400, 1, -1,
                                     VolumeRenderSettings{false, false, false, .5f});
    renderer.hybridSettings(off);
    require(renderer.pick({.5f, .5f}, {0, 0, size, size}, camera, 40, 400, 1, -1,
                          VolumeRenderSettings{false, false, false, .5f}) == picked,
            "Hybrid meshes changed volume-only picking");
    renderer.topologyEnabled(false);

    MedicalVolume native;
    native.dimensions = volume.dimensions; native.density = volume.density;
    const auto nativeTree = trilinearProductionTree(native);
    const TrilinearExploration nativeExploration(nativeTree, native);
    BranchTransfer nativeTransfer(nativeExploration.hierarchy);
    renderer.topology(nativeTree, nativeExploration, nativeTransfer);
    const auto nativeOwner = renderer.classify({2, 2, 2});
    const auto nativeGlobal = image(renderer, hybrid, camera);
    for (auto &point : transfer.points) point = {0, 1, 1, .2f};
    for (auto &override : nativeTransfer.overrides) override = transfer;
    renderer.branchTransfer(nativeExploration, nativeTransfer);
    require(glm::length(image(renderer, hybrid, camera) - nativeGlobal) > .01f,
            "Native trilinear local TF did not affect hybrid DVR");
    require(renderer.classify({2, 2, 2}) == nativeOwner,
            "Hybrid changed native trilinear ownership");
    renderer.upload(volume); // Release borrowed tree pointers before fixture exit.

    // Mesh contributions in front of/behind CT and rays missing its bounds.
    mesh.clear(); sheet(mesh, -2, 1); sheet(mesh, 6, 2);
    renderer.hybridSurfaces(mesh);
    hybrid.volume = false;
    close(image(renderer, hybrid, camera), expected, "Meshes outside CT were lost");
    hybrid.volume = true;
    auto distant = camera;
    distant.distance = 8;
    close(image(renderer, hybrid, distant, {0, 0, size, size}, 1, -1, 60), expected,
          "Ray missing CT lost visible surface fragments");

    // Long lists and exhausted pools must produce visible invalid-frame markers.
    mesh.clear();
    for (int i = 0; i < 129; ++i) sheet(mesh, 1 + .001f*i, 1);
    renderer.hybridSurfaces(mesh);
    hybrid.volume = false; hybrid.memoryMiB = 128;
    close(image(renderer, hybrid, camera), {1, 0, 1}, "Long list was silently truncated");
    require(renderer.hybridStats().longLists > 0, "Missing long-list diagnostic");
    hybrid.memoryMiB = 1;
    close(image(renderer, hybrid, camera), {1, 0, 1}, "Pool overflow was silently ignored");
    require(renderer.hybridStats().overflow > 0, "Missing pool-overflow diagnostic");
    // Next frame must reset all heads/counters and survive a resize/budget change.
    renderer.hybridSurfaces({});
    close(image(renderer, hybrid, camera, {3, 7, 96, 80}), background, "Stale PPLL data survived clearing");
    require(renderer.hybridStats().fragments == 0, "Counters not reset");
    renderer.segmentationLabels(std::vector<uint8_t>(125, 1));
    image(renderer, hybrid, camera);
    require(renderer.hybridTriangles() == 300, "Dataset labels did not generate registered meshes");
    require(volume.density == std::vector<float>(125, 40) && volume.mask == std::vector<uint8_t>(125, 1),
            "Hybrid modified source CT or mask");
  }
  glDeleteFramebuffers(1, &fbo); glDeleteTextures(1, &texture);
  std::cout << "Hybrid composition, topology and overflow tests passed\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n'; return 1;
}
