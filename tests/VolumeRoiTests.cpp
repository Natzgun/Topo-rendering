#include "topology/medical/Volume.hpp"
#include "topology/medical/TrilinearContourTree.hpp"
#include "topology/medical/VolumeTopology.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition) throw std::runtime_error(message);
}
template <class F> void rejects(F operation) {
  bool rejected = false;
  try { operation(); } catch (const std::invalid_argument &) { rejected = true; }
  require(rejected, "Invalid ROI input was accepted");
}
} // namespace
int main() {
  try {
    MedicalVolume v;
    v.dimensions = {9, 7, 5};
    v.voxelToPatient[0][0] = -.5f;
    v.voxelToPatient[1][1] = 2;
    v.voxelToPatient[2][2] = 5;
    v.voxelToPatient[3] = {10, 20, 30, 1};
    v.density.resize(315);
    v.labels.assign(315, 0);
    const auto id = [](int x, int y, int z) { return (z * 7 + y) * 9 + x; };
    for (unsigned i = 0; i < v.density.size(); ++i) v.density[i] = float(i) - 200;
    v.labels[id(4, 3, 2)] = 4; // Not a liver: any selected label can define a box.
    const auto native = v.density;
    const auto labels = v.labels;
    const auto box = organVolumeBox(v, 4, 1);
    require(box.low == glm::ivec3(2, 2, 1) && box.high == glm::ivec3(7, 5, 4),
            "Physical ROI margin ignored anisotropic/reflected spacing");
    const auto cropped = cropMedicalVolume(v, box);
    require(cropped.dimensions == glm::ivec3(5, 3, 3) && cropped.organs == std::vector<int>{4},
            "Crop dimensions or available labels are wrong");
    const auto rectangular = cropRectangularVolume(v, box, ScalarField::Hounsfield);
    require(rectangular.count == 45 && rectangular.density == cropped.density &&
                rectangular.scalar == rectangular.density && rectangular.offset == box.low &&
                rectangular.contextMask.empty() &&
                std::all_of(rectangular.mask.begin(), rectangular.mask.end(), [](auto m) { return m == 1; }),
            "Discrete rectangular domain still masks surrounding tissue");
    for (int z = 0; z < 3; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 5; ++x) {
      const auto local = (z * 3 + y) * 5 + x;
      require(cropped.density[local] == v.density[id(x + 2, y + 2, z + 1)] &&
                  cropped.labels[local] == v.labels[id(x + 2, y + 2, z + 1)],
              "Box crop modified HU, masked background or resampled labels");
      const auto a = cropped.voxelToPatient * glm::vec4(x, y, z, 1);
      const auto b = v.voxelToPatient * glm::vec4(x + 2, y + 2, z + 1, 1);
      require(glm::length(a - b) < 1e-6f, "Crop changed patient coordinates");
      require(rectangular.sourceIds[local] == unsigned(id(x + 2, y + 2, z + 1)),
              "Rectangular analysis lost original CT voxel provenance");
    }
    const auto height = cropRectangularVolume(v, box, ScalarField::SuperiorHeight);
    require(height.minimum == 35 && height.maximum == 45,
            "Rectangular height field lost patient-space crop translation");
    for (const auto &graph : {volumeMapper(rectangular, 4, .35f), volumeReebGraph(rectangular),
                             volumeContourTreePL(rectangular), volumeMergeTree(rectangular, false), volumeMergeTree(rectangular, true)}) {
      std::vector<bool> covered(rectangular.count);
      for (const auto &node : graph.nodes)
        for (auto voxel : node.members) {
          require(voxel < covered.size(), "Graph ROI points outside rectangular domain");
          covered[voxel] = true;
        }
      require(std::all_of(covered.begin(), covered.end(), [](bool value) { return value; }),
              "A discrete algorithm excluded unlabeled voxels inside the box");
    }
    const auto tree = trilinearProductionTree(cropped);
    require(tree.nativeSource == &cropped && tree.vertexRegions.size() == 45 &&
                tree.arcs.size() + 1 == tree.nodes.size(),
            "Cropped field did not produce a native trilinear tree");
    for (const auto &region : tree.vertexRegions)
      require(region.kind != ContourRegion::Kind::Outside, "Background inside box lost its owner");
    const auto whole = cropMedicalVolume(v, {{0, 0, 0}, v.dimensions});
    require(whole.density == native && whole.labels == labels, "Full-box crop changed native data");
    v.listSegmentation = true;
    v.labels.assign(315, 0);
    v.labels[id(4, 3, 2)] = 1;
    v.labels[id(7, 5, 3)] = 2; // Tumor extends beyond liver bounds.
    const auto liver = organVolumeBox(v, 1, 0), tumor = organVolumeBox(v, 2, 0);
    require(liver.low == glm::ivec3(4, 3, 2) && liver.high == glm::ivec3(8, 6, 4) &&
                liver.low == tumor.low && liver.high == tumor.high,
            "LiST crop must include both liver and tumor for either selection");
    const auto localTumor = organVolumeBox(v, 2, 0, false);
    require(localTumor.low == glm::ivec3(6, 4, 2) && localTumor.high == glm::ivec3(8, 6, 4),
            "Selected-label ROI still includes the whole liver");
    const auto localSamples = cropRectangularVolume(v, localTumor, ScalarField::Hounsfield);
    require(localSamples.count == 8 &&
                std::all_of(localSamples.mask.begin(), localSamples.mask.end(), [](auto m) { return m == 1; }),
            "Local tumor box must retain unlabeled surrounding samples");
    const auto clipped = organVolumeBox(v, 1, 100);
    require(clipped.low == glm::ivec3(0) && clipped.high == v.dimensions,
            "Large margin was not clipped to acquisition bounds");
    v.voxelToPatient[1][0] = 2; // Shear increases the x padding for a physical ball.
    const auto sheared = organVolumeBox(v, 1, 1);
    require(sheared.low.x == 1 && sheared.high.x == 9,
            "Physical padding ignored affine shear");
    const VolumeBox full{{0,0,0}, v.dimensions};
    const auto contrast = cropRectangularVolume(v, box, ScalarField::LocalContrast);
    const auto fullContrast = cropRectangularVolume(v, full, ScalarField::LocalContrast);
    auto flat = v;
    flat.density.assign(v.density.size(), -75.f);
    const auto flatContrast = cropRectangularVolume(flat, full, ScalarField::LocalContrast);
    require(flatContrast.minimum == 0 && flatContrast.maximum == 0, "Constant CT gained a contrast boundary");
    for (unsigned i = 0; i < contrast.count; ++i) {
      const auto p = contrast.coordinates(i) + box.low;
      double sum = 0, weight = 0;
      for (unsigned j = 0; j < fullContrast.count; ++j) {
        const auto delta = glm::dmat3(v.voxelToPatient) * glm::dvec3(fullContrast.coordinates(j) - p);
        const double d2 = glm::dot(delta, delta);
        if (d2 > 225) continue;
        const auto w = std::exp(-d2 / 50.);
        sum += w * native[j]; weight += w;
      }
      const auto src = contrast.sourceIds[i];
      require(contrast.scalar[i] == fullContrast.scalar[src] && contrast.density[i] == native[src] &&
              std::abs(contrast.scalar[i] - (native[src] - sum / weight)) < 1e-5,
              "Local contrast ignored source halo, the sheared metric or changed original HU");
    }
    rejects([&] { organVolumeBox(v, 3, 1); });
    rejects([&] { organVolumeBox(v, 0, 1); });
    rejects([&] { organVolumeBox(v, 1, -1); });
    rejects([&] { organVolumeBox(v, 1, std::numeric_limits<float>::quiet_NaN()); });
    rejects([&] { cropMedicalVolume(v, {{0, 0, 0}, {1, 2, 2}}); });
    rejects([&] { cropMedicalVolume(v, {{-1, 0, 0}, v.dimensions}); });
    v.labels.assign(315, 0);
    v.labels[0] = 1;
    const auto tiny = organVolumeBox(v, 1, 0);
    require(tiny.low == glm::ivec3(0) && tiny.high == glm::ivec3(2),
            "Single-sample ROI must expand to a valid trilinear box");
    v.labels.clear();
    require(cropMedicalVolume(v, {{0, 0, 0}, v.dimensions}).labels.empty(),
            "Explicit box must support a CT without segmentation");
    rejects([&] { organVolumeBox(v, 1, 1); });
    v.voxelToPatient[0] = glm::vec4(0);
    rejects([&] { cropMedicalVolume(v, {{0, 0, 0}, v.dimensions}); });
    require(v.density == native, "ROI operations modified source HU");
    std::cout << "PASS rectangular ROI, physical margins, native HU and trilinear ownership\n";
  } catch (const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
}
