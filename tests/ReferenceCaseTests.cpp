// WP1: TotalSegmentator-style cases (ct.nii.gz + segmentations/<name>.nii.gz).
#include "topology/medical/ReferenceCase.hpp"
#include "topology/medical/ResearchSeries.hpp"
#include "topology/medical/TrilinearCache.hpp"
#include <zlib.h>
#include <array>
#include <cstring>
#include <filesystem>
#include <functional>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

using namespace topology;
namespace fs = std::filesystem;
namespace {
int failures = 0;
void check(bool condition, const std::string &message) {
  if (!condition) {
    ++failures;
    std::cerr << "FAIL: " << message << '\n';
  }
}
bool throws(const std::function<void()> &f, const std::string &needle) {
  try {
    f();
  } catch (const std::exception &e) {
    if (std::string(e.what()).find(needle) != std::string::npos) return true;
    std::cerr << "unexpected message: " << e.what() << '\n';
    return false;
  }
  return false;
}

constexpr glm::ivec3 dims{6, 5, 4};
// TotalSegmentator v2 leaves xyzt_units at 0; units=2 means millimetres.
void writeNifti(const fs::path &path, const std::vector<float> &values, glm::vec3 spacing,
                glm::vec3 origin, int units, bool asFloat) {
  std::array<unsigned char, 352> h{};
  const auto put = [&](auto v, std::size_t offset) { std::memcpy(h.data() + offset, &v, sizeof(v)); };
  put(int32_t{348}, 0);
  const int16_t dim[8]{3, int16_t(dims.x), int16_t(dims.y), int16_t(dims.z), 1, 1, 1, 1};
  std::memcpy(h.data() + 40, dim, sizeof(dim));
  put(int16_t(asFloat ? 16 : 4), 70);
  put(int16_t(asFloat ? 32 : 16), 72);
  for (int a = 0; a < 3; ++a) put(spacing[a], 80 + 4 * a);
  put(352.f, 108);
  put(1.f, 112);
  h[123] = static_cast<unsigned char>(units);
  put(int16_t{2}, 254);
  for (int r = 0; r < 3; ++r) {
    put(r == 0 ? spacing.x : 0.f, 280 + 16 * r);
    put(r == 1 ? spacing.y : 0.f, 284 + 16 * r);
    put(r == 2 ? spacing.z : 0.f, 288 + 16 * r);
    put(origin[r], 292 + 16 * r);
  }
  std::memcpy(h.data() + 344, "n+1\0", 4);
  std::unique_ptr<gzFile_s, decltype(&gzclose)> file(gzopen(path.c_str(), "wb"), &gzclose);
  gzwrite(file.get(), h.data(), h.size());
  for (float v : values) {
    if (asFloat) gzwrite(file.get(), &v, 4);
    else {
      const auto s = static_cast<int16_t>(v);
      gzwrite(file.get(), &s, 2);
    }
  }
}
unsigned id(int x, int y, int z) { return (z * dims.y + y) * dims.x + x; }

struct Fixture {
  fs::path root, ct, segmentations;
  ResearchSeries series;
  Fixture() {
    root = fs::temp_directory_path() / ("reference-case-" + std::to_string(::getpid()));
    fs::remove_all(root);
    segmentations = root / "segmentations";
    fs::create_directories(segmentations);
    ct = root / "ct.nii.gz";
    std::vector<float> hu(dims.x * dims.y * dims.z, -100);
    for (int z = 0; z < dims.z; ++z)
      for (int y = 0; y < dims.y; ++y) hu[id(1, y, z)] = 60, hu[id(4, y, z)] = 200;
    writeNifti(ct, hu, {1.5f, 1.5f, 1.5f}, {-10, 5, 2}, 0, false);
    series = loadResearchSeries(ct, ResearchSequence::Ct, {}, true);
  }
  ~Fixture() { fs::remove_all(root); }
};
} // namespace

int main() {
  Fixture f;
  check(throws([&] { loadResearchSeries(f.ct, ResearchSequence::Ct); }, "units"),
        "unspecified units still require an explicit opt-in");

  // Round trip: masks written with the native writer come back as the same source IDs.
  const std::vector<unsigned> liver{id(1, 0, 0), id(1, 1, 0), id(1, 2, 3)};
  const std::vector<unsigned> spleen{id(4, 0, 0), id(1, 2, 3), id(4, 4, 3)}; // shares one voxel
  writeResearchMask(f.series, liver, f.segmentations / "liver.nii.gz");
  writeResearchMask(f.series, spleen, f.segmentations / "spleen.nii.gz");
  writeResearchMask(f.series, {}, f.segmentations / "pancreas.nii.gz");

  ReferenceCaseOptions options;
  options.assumeUnspecifiedMm = true;
  const auto reference = loadReferenceCase(f.ct, f.segmentations,
      {"liver", "spleen", "pancreas", "aorta"}, options);
  check(reference.volume.dimensions == dims, "dimensions of the case");
  check(reference.volume.density.at(id(4, 0, 0)) == 200 && reference.volume.density.at(0) == -100,
        "density holds the raw HU without an analysis field");
  check(reference.unitsAssumedMm, "the case records that units were assumed to be mm");
  check(reference.ctSha256 == researchFileSha256(f.ct), "CT hash is recorded");
  check(reference.structures.size() == 4, "one entry per requested structure, in order");
  check(reference.structures[0].name == "liver" && reference.structures[0].sourceIds == liver,
        "liver round trip keeps sorted source IDs");
  check(reference.structures[1].sourceIds == spleen && reference.structures[1].evaluable(),
        "spleen round trip");
  check(!reference.structures[2].evaluable() && reference.structures[2].status == "not evaluable: empty mask",
        "empty mask is not evaluable: '" + reference.structures[2].status + "'");
  check(!reference.structures[3].evaluable() && reference.structures[3].status == "not evaluable: missing mask",
        "missing mask is not evaluable: '" + reference.structures[3].status + "'");
  check(reference.overlaps.size() == 1 && reference.overlaps[0].a == "liver" &&
            reference.overlaps[0].b == "spleen" && reference.overlaps[0].voxels == 1,
        "overlap between masks is reported, not resolved");

  check(listReferenceStructures(f.segmentations) == std::vector<std::string>{"liver", "pancreas", "spleen"},
        "available structures are listed by file name, sorted");

  // Viewer: a loose TotalSegmentator CT also loads its masks as 6 anatomical groups.
  writeResearchMask(f.series, {id(0, 4, 3)}, f.segmentations / "rib_left_1.nii.gz");
  MedicalSource ts;
  ts.ctFile = f.ct.string();
  const auto grouped = loadMedicalSource(ts);
  check(grouped.labels.size() == grouped.density.size() && grouped.labels.at(id(1, 0, 0)) == 1 &&
            grouped.labels.at(id(4, 0, 0)) == 1 && grouped.labels.at(id(0, 4, 3)) == 4 && grouped.labels.at(0) == 0,
        "liver and spleen become abdominal organs (1), a rib becomes bone (4)");
  check(grouped.organs == std::vector<int>{1, 4}, "present groups are listed");
  check(std::string(organName(grouped, 1)) == "Abdominal organs" && std::string(organName(grouped, 4)) == "Bone",
        "group names replace the CT-ORG names");
  check(totalSegmentatorGroup("lung_upper_lobe_left") == 3 && totalSegmentatorGroup("aorta") == 2 &&
            totalSegmentatorGroup("autochthon_right") == 5 && totalSegmentatorGroup("vertebrae_L1") == 4 &&
            totalSegmentatorGroup("esophagus") == 6 && totalSegmentatorGroup("kidney_cyst_left") == 1,
        "TotalSegmentator structures map to anatomical groups");
  fs::remove(f.segmentations / "rib_left_1.nii.gz");

  // A mask on another grid (shifted origin) is rejected.
  auto shifted = f.series;
  shifted.voxelToPatient[3].x += 3;
  writeResearchMask(shifted, liver, f.segmentations / "kidney_left.nii.gz");
  check(throws([&] { loadReferenceCase(f.ct, f.segmentations, {"kidney_left"}, options); }, "affine"),
        "a mask with a different affine is rejected");

  // Analysis field: same grid replaces density; another grid is rejected.
  std::vector<float> smooth(dims.x * dims.y * dims.z, 0.25f);
  smooth[id(2, 2, 2)] = 42.5f;
  writeNifti(f.root / "field.nii.gz", smooth, {1.5f, 1.5f, 1.5f}, {-10, 5, 2}, 0, true);
  options.analysisField = f.root / "field.nii.gz";
  const auto analysed = loadReferenceCase(f.ct, f.segmentations, {"liver"}, options);
  check(analysed.volume.density.at(id(2, 2, 2)) == 42.5f && analysed.volume.density.at(0) == 0.25f,
        "the analysis field replaces density");
  check(analysed.volume.rawDensity.size() == analysed.volume.density.size() &&
            analysed.volume.rawDensity.at(id(4, 0, 0)) == 200 && analysed.volume.rawDensity.at(0) == -100,
        "the original HU are kept beside the analysis field");
  check(analysed.fieldSha256 == researchFileSha256(f.root / "field.nii.gz") &&
            analysed.fieldPath == (f.root / "field.nii.gz").string(),
        "the analysis field identity is recorded");
  writeNifti(f.root / "moved.nii.gz", smooth, {1.5f, 1.5f, 2.0f}, {-10, 5, 2}, 0, true);
  options.analysisField = f.root / "moved.nii.gz";
  check(throws([&] { loadReferenceCase(f.ct, f.segmentations, {"liver"}, options); }, "affine"),
        "an analysis field with another affine is rejected");

  // The same check is available for the viewer's MedicalVolume.
  MedicalVolume viewer;
  viewer.dimensions = dims;
  viewer.voxelToPatient = f.series.voxelToPatient;
  viewer.density = f.series.original;
  const auto info = applyAnalysisField(viewer, f.root / "field.nii.gz", true);
  check(viewer.density.at(id(2, 2, 2)) == 42.5f && info.name == "field.nii.gz",
        "applyAnalysisField replaces the viewer density");

  // Viewer source: a loose TotalSegmentator CT plus an analysis field.
  MedicalSource source;
  source.ctFile = f.ct.string();
  source.analysisField = (f.root / "field.nii.gz").string();
  const auto loaded = loadMedicalSource(source); // Exact field values by default.
  check(loaded.density.at(id(2, 2, 2)) == 42.5f && loaded.ctFile == f.ct.string() &&
            loaded.labels.size() == loaded.density.size() && // segmentations/ next to the CT

            loaded.analysisField == "field.nii.gz" && loaded.dimensions == dims,
        "loadMedicalSource opens a loose CT and records the active analysis field");
  check(loaded.rawDensity.size() == loaded.density.size() && loaded.rawDensity.at(id(4, 0, 0)) == 200 &&
            loaded.rawDensity.at(id(2, 2, 2)) == -100,
        "the original HU stays available next to the analysis field");
  // The viewer rounds fractional fields to 1 HU: the exact GPU classifier certifies
  // integer values quickly and stalls on arbitrary binary fractions.
  // Only the trilinear viewer rounds (its exact GPU classifier); TTK trees keep the
  // continuous field, because integer plateaus are tie-broken by index there.
  auto rounded = loadMedicalSource(source);
  quantizeAnalysisField(rounded, 1);
  check(rounded.density.at(id(2, 2, 2)) == 43 && rounded.density.at(0) == 0 && rounded.rawDensity.at(id(4, 0, 0)) == 200,
        "quantizing rounds the analysis field to 1 HU and keeps the original HU untouched");
  check(rounded.analysisField == "field.nii.gz (1 HU)", "the active field name records the quantization");
  auto plain = loadMedicalSource([&] { auto raw = source; raw.analysisField.clear(); return raw; }());
  quantizeAnalysisField(plain, 1);
  check(plain.density.at(id(4, 0, 0)) == 200 && plain.analysisField.empty(), "raw HU is never quantized");
  const auto cropped = cropMedicalVolume(loaded, VolumeBox{{1, 1, 1}, {5, 4, 4}});
  const auto local = [](int x, int y, int z) { return unsigned((z * 3 + y) * 4 + x); };
  check(cropped.analysisField == "field.nii.gz" && cropped.rawDensity.size() == cropped.density.size() &&
            cropped.density.at(local(1, 1, 1)) == 42.5f && cropped.rawDensity.at(local(0, 0, 0)) == 60,
        "a crop keeps the field name and the aligned original HU");
  const auto organ = cropRectangularVolume(loaded, VolumeBox{{1, 1, 1}, {5, 4, 4}}, ScalarField::Hounsfield);
  check(organ.renderDensity.size() == organ.density.size() && organ.density.at(local(1, 1, 1)) == 42.5f &&
            organ.renderDensity.at(local(0, 0, 0)) == 60,
        "the analysis box keeps the original HU for rendering next to the field");
  source.analysisField.clear();
  const auto raw = loadMedicalSource(source);
  check(raw.rawDensity.empty(), "without a field there is no second copy of the CT");
  check(raw.skippedLabels.size() == 1 && raw.skippedLabels[0].rfind("kidney_left:", 0) == 0,
        "a mask on another grid is skipped and reported, the CT still opens");
  check(raw.density.at(id(4, 0, 0)) == 200 && raw.analysisField.empty(), "without a field the viewer keeps raw HU");
  source.analysisField = (f.root / "moved.nii.gz").string();
  check(throws([&] { loadMedicalSource(source); }, "affine"), "the viewer rejects a field on another grid");

  // The trilinear cache keys on the field bytes: an analysis field never reuses the raw tree.
  const auto cache = f.root / "cache";
  source.analysisField.clear();
  const auto rawVolume = loadMedicalSource(source);
  source.analysisField = (f.root / "field.nii.gz").string();
  const auto fieldVolume = loadMedicalSource(source);
  check(!cachedTrilinearProductionTree(rawVolume, cache).hit, "cold raw tree is built");
  check(!cachedTrilinearProductionTree(fieldVolume, cache).hit, "the analysis field gets its own cache entry");
  check(cachedTrilinearProductionTree(fieldVolume, cache).hit, "the same field reuses its entry");

  if (failures) return 1;
  std::cout << "PASS reference cases: round trip, overlap, empty/missing masks and analysis field\n";
  return 0;
}
