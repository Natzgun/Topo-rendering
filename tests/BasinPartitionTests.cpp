#include "topology/medical/BasinNavigation.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool value, const char *message) {
  if (!value) throw std::runtime_error(message);
}
ResearchSeries phantom() {
  ResearchSeries v{ResearchSequence::Ct, {}, {}, {15, 4, 4}, glm::mat4(1), {}};
  v.voxelToPatient[0] = {-2, 0, 0, 0};
  v.voxelToPatient[1] = {.4f, 1.5f, 0, 0};
  v.voxelToPatient[2] = {0, 0, 3, 0};
  v.voxelToPatient[3] = {12, -4, 9, 1};
  v.original.resize(15 * 4 * 4);
  return v;
}
void physicalField() {
  auto v = phantom();
  const VolumeBox whole{{0, 0, 0}, v.dimensions}, inner{{1, 1, 1}, {12, 3, 3}};
  std::fill(v.original.begin(), v.original.end(), 100.f);
  const auto flat = researchEdgeField(v, whole, {});
  require(flat.minimum == 0 && flat.maximum == 0, "Constant signal gained a spurious boundary");
  for (unsigned i = 0; i < flat.count; ++i) {
    const auto pos = v.voxelToPatient * glm::vec4(glm::vec3(flat.coordinates(i)), 1);
    v.original[i] = 2 * pos.x - 3 * pos.y + 6 * pos.z;
  }
  const auto exact = researchEdgeField(v, whole, {}, .1);
  for (auto value : exact.scalar)
    require(std::abs(value - 7) < 1e-5, "Physical derivative is wrong on sheared/reflected grid");
  const auto g = researchEdgeField(v, whole, {});
  const auto crop = researchEdgeField(v, inner, {});
  for (unsigned i = 0; i < crop.count; ++i)
    require(crop.scalar[i] == g.scalar[crop.sourceIds[i]] && crop.density[i] == v.original[crop.sourceIds[i]],
            "ROI introduced an artificial edge or modified the source signal");
}
void maskRoundTrip() {
  const auto series = phantom();
  const VolumeBox box{{2, 1, 1}, {13, 4, 4}};
  const auto crop = researchAnalysisBox(series, box, {});
  const std::vector<unsigned> ids{crop.sourceIds[0], crop.sourceIds[13], crop.sourceIds.back()};
  auto pattern = (std::filesystem::temp_directory_path() / "topology-mask-XXXXXX").string();
  require(mkdtemp(pattern.data()), "Cannot create mask fixture directory");
  struct Cleanup {
    std::filesystem::path path;
    ~Cleanup() { std::error_code ec; std::filesystem::remove_all(path, ec); }
  } cleanup{pattern};
  const auto path = cleanup.path / "mask.nii.gz";
  writeResearchMask(series, ids, path);
  const auto reloaded = loadResearchSeries(path, ResearchSequence::Ct);
  require(reloaded.dimensions == series.dimensions && reloaded.voxelToPatient == series.voxelToPatient,
          "Mask round trip changed the native grid or reflected/sheared affine");
  const auto mask = loadResearchLabels(series, path);
  for (unsigned i = 0; i < mask.size(); ++i)
    require(mask[i] == std::binary_search(ids.begin(), ids.end(), i), "Mask round trip changed source IDs");
  bool refused = false;
  try { writeResearchMask(series, {}, path); } catch (const std::runtime_error &) { refused = true; }
  require(refused && loadResearchLabels(series, path) == mask, "Export overwrote an existing mask");
  refused = false;
  try { writeResearchMask(series, {ids[0], ids[0]}, cleanup.path / "duplicate.nii.gz"); }
  catch (const std::invalid_argument &) { refused = true; }
  require(refused, "Repeated source ID was silently accepted");
}
void slabPhantom() {
  auto v = phantom();
  const VolumeBox whole{{0, 0, 0}, v.dimensions};
  std::fill(v.original.begin(), v.original.end(), 10.f);
  for (unsigned i = 0; i < v.original.size(); ++i)
    if (i % v.dimensions.x == 7) v.original[i] = 40.f;
  const auto field = researchEdgeField(v, whole, {});
  const auto withSlab = minimumBasins(field, 0);
  const auto positive = field.index({3, 1, 1}), negative = field.index({11, 1, 1});
  require(!withSlab.constantField && withSlab.owner.at(positive) != withSlab.owner.at(negative),
          "Visible contrast slab did not separate equal-signal interiors");
  for (unsigned i = 0; i < field.count; ++i) if (field.coordinates(i).x >= 10)
    require(withSlab.owner.at(i) != withSlab.owner.at(positive), "Slab phantom leaked into the far interior");
  std::fill(v.original.begin(), v.original.end(), 10.f);
  const auto withoutSlab = minimumBasins(researchEdgeField(v, whole, {}), 0);
  require(withoutSlab.constantField && withoutSlab.owner.empty(), "Invented a boundary after removing the slab");
}
constexpr double sweepQ[]{0, .02, .05, .10};

struct PhantomSweep {
  std::optional<std::size_t> firstShared;
  unsigned peakNeighborLeak = 0;
};

PhantomSweep reportPhantomSweep(const char *name, const OrganVolume &field,
                        const std::vector<uint8_t> &reference,
                        unsigned positive, unsigned negative) {
  // Fixture labels are used only after computing the partition. 1 = target,
  // 2 = neighbor, 3 = thin target tip (included in target), 0 = other.
  require(reference.at(negative) == 2 && reference.at(positive) == 1,
          "Phantom marks must lie in the intended interiors");
  const auto targets = std::count(reference.begin(), reference.end(), 1) +
                       std::count(reference.begin(), reference.end(), 3);
  const auto neighbors = std::count(reference.begin(), reference.end(), 2);
  const auto tips = std::count(reference.begin(), reference.end(), 3);
  std::vector<BasinPartition> levels;
  PhantomSweep sweep;
  for (auto q : sweepQ) {
    auto p = minimumBasins(field, q);
    require(!p.constantField && p.owner.size() == field.count, "Expected a nonconstant phantom partition");
    const auto focus = p.owner.at(positive), neighbor = p.owner.at(negative);
    if (focus == neighbor && !sweep.firstShared) sweep.firstShared = levels.size();
    unsigned hit = 0, leaked = 0, tipHit = 0, other = 0;
    for (unsigned i = 0; i < field.count; ++i) if (p.owner[i] == focus) {
      hit += reference[i] == 1 || reference[i] == 3;
      leaked += reference[i] == 2;
      tipHit += reference[i] == 3;
      other += reference[i] == 0;
    }
    require(hit + leaked + other == p.regions.at(focus).end - p.regions.at(focus).begin,
            "Reference counts do not cover the candidate support");
    sweep.peakNeighborLeak = std::max(sweep.peakNeighborLeak, leaked);
    std::cout << name << ',' << q << ',' << p.threshold << ',' << p.regions.size() << ','
              << p.regions.at(focus).minimumSourceId << ',' << p.regions.at(neighbor).minimumSourceId << ','
              << hit << ',' << targets << ',' << leaked << ',' << neighbors << ',' << tipHit << ',' << tips
              << ',' << other << '\n';
    levels.push_back(std::move(p));
  }
  const auto first = firstMarkedBasinLeak(levels, positive, negative);
  require(first.has_value() == sweep.firstShared.has_value() && (!first || first->step == *sweep.firstShared),
          "First marked leak disagreed with the sampled curve");
  if (first && first->step > 0) {
    require(std::binary_search(first->added.begin(), first->added.end(), negative),
            "Newly shared negative mark is missing from added support");
  }
  std::cout << "# " << name << " first shared q: "
            << (first ? std::to_string(levels[first->step].q) : "none sampled");
  if (first && first->step > 0)
    std::cout << "; added=" << first->added.size() << "; lost=" << first->lost.size();
  std::cout << '\n';
  return sweep;
}

void subvoxelSlabPhantom() {
  // Planar slab integrated analytically over each native voxel along x.
  // Shift from a voxel center to a face: identical physical contrast integral,
  // but two weaker samples at the face. Thickness is 0.6 mm (< 2 mm spacing).
  auto v = phantom();
  v.voxelToPatient[1].x = 0; // Slab is perpendicular to the reflected x axis.
  const VolumeBox box{{1, 0, 0}, {14, 4, 4}};
  constexpr double spacing = 2, thickness = .6;
  const auto control = [](double center, double x) {
    return std::max(0., std::min(x + spacing / 2, center + thickness / 2) -
                         std::max(x - spacing / 2, center - thickness / 2));
  };
  for (double center : {14., 15.}) {
    double integral = 0;
    for (int x = 0; x < v.dimensions.x; ++x) integral += control(center, x * spacing);
    require(std::abs(integral - thickness) < 1e-10, "Partial-volume slab lost its contrast integral");
    for (unsigned id = 0; id < v.original.size(); ++id)
      v.original[id] = float(10 + 30 * control(center, (id % v.dimensions.x) * spacing) / spacing);
    const auto field = researchEdgeField(v, box, {});
    const auto positive = field.index({2, 1, 1}), negative = field.index({10, 1, 1});
    std::vector<uint8_t> reference(field.count);
    for (unsigned i = 0; i < field.count; ++i) {
      const auto x = (field.coordinates(i).x + box.low.x) * spacing;
      if (x + spacing / 2 <= center - thickness / 2) reference[i] = 1;
      if (x - spacing / 2 >= center + thickness / 2) reference[i] = 2;
    }
    const auto w0 = minimumBasins(field, 0);
    require(w0.owner.at(positive) != w0.owner.at(negative),
            "W0 lost the two equal-signal interiors in the sampled subvoxel slab");
    for (unsigned i = 0; i < field.count; ++i) if (field.coordinates(i).x >= 10)
      require(w0.owner.at(i) != w0.owner.at(positive), "W0 in the subvoxel slab reached the far interior");
    const auto sweep = reportPhantomSweep(center == 14 ? "slab_0.6mm_center" : "slab_0.6mm_face",
                                          field, reference, positive, negative);
    require(!sweep.firstShared && sweep.peakNeighborLeak == 0,
            "Subvoxel slab leaked across the reference interior during the sweep");
  }
}

void sacVesselPhantom() {
  // Tube along x; lateral sac joins it across y=3 mm. Only the signal in a
  // band at the neck changes. Same native reference and marks in both arms.
  ResearchSeries v{ResearchSequence::Mra, {}, {}, {41, 33, 23}, glm::mat4(1), {}};
  v.voxelToPatient[0].x = .8f;
  v.voxelToPatient[1].y = .9f;
  v.voxelToPatient[2].z = 1.25f;
  const VolumeBox whole{{0, 0, 0}, v.dimensions};
  OrganVolume grid;
  grid.dimensions = v.dimensions;
  const auto count = unsigned(v.dimensions.x * v.dimensions.y * v.dimensions.z);
  v.original.resize(count);
  std::vector<uint8_t> reference(count), neck(count);
  for (unsigned i = 0; i < count; ++i) {
    const glm::vec3 p = glm::mat3(v.voxelToPatient) * glm::vec3(grid.coordinates(i) - glm::ivec3(20, 13, 11));
    const bool tube = p.y * p.y + p.z * p.z <= 3.8f * 3.8f;
    const auto relative = p - glm::vec3(0, 6.3f, 0);
    const bool sac = glm::dot(relative, relative) <= 5.3f * 5.3f;
    const bool lumen = tube || (p.y >= 3.f && sac);
    if (lumen) reference[i] = p.y >= 3.f && sac ? (p.y > 9.9f ? 3 : 1) : 2;
    neck[i] = sac && lumen && std::abs(p.y - 3.f) < .9f;
    v.original[i] = lumen ? 100.f : 10.f;
  }
  // Use a fixed calibration box containing the parent tube and background,
  // away from the neck; calibrate both arms identically, without using labels.
  const VolumeBox calibration{{3, 8, 7}, {12, 18, 16}};
  const auto normalization = calibrateResearchSeries(v, calibration, false);
  const auto positive = grid.index({20, 20, 11}), negative = grid.index({20, 13, 11});
  for (int y = 13; y <= 20; ++y)
    require(v.original.at(grid.index({20, y, 11})) == 100, "Continuous-lumen control has a gap at the neck");
  const auto continuous = researchEdgeField(v, whole, normalization);
  for (unsigned i = 0; i < count; ++i) if (neck[i]) v.original[i] = 35.f;
  const auto contrastNormalization = calibrateResearchSeries(v, calibration, false);
  require(contrastNormalization.median == normalization.median && contrastNormalization.iqr == normalization.iqr,
          "Neck intervention changed the calibration rather than just the input boundary");
  const auto contrast = researchEdgeField(v, whole, contrastNormalization);
  const auto neckFace = grid.index({20, 15, 11});
  const auto remoteWall = grid.index({4, 17, 11});
  require(contrast.scalar[neckFace] > continuous.scalar[neckFace] &&
          continuous.scalar[remoteWall] > 0 && continuous.scalar[remoteWall] == contrast.scalar[remoteWall],
          "Neck contrast must add a local edge without changing the remote exterior wall");
  require(std::count(reference.begin(), reference.end(), 3) > 0, "Sac tip reference is empty");
  const auto separated = reportPhantomSweep("sac_neck_contrast", contrast, reference, positive, negative);
  const auto fused = reportPhantomSweep("sac_continuous_lumen", continuous, reference, positive, negative);
  require(!separated.firstShared && separated.peakNeighborLeak == 0 && fused.firstShared &&
          *fused.firstShared > 0 && fused.peakNeighborLeak > 0,
          "Expected a first marked leak only in the continuous-lumen sweep");
}

void flairMassPhantom() {
  // Fixed reference on an anisotropic native grid. The two bright masses
  // meet at y=0, but only partially overlap in projection along +y.
  ResearchSeries v{ResearchSequence::Flair, {}, {}, {35, 33, 23}, glm::mat4(1), {}};
  v.voxelToPatient[0].x = .8f;
  v.voxelToPatient[1].y = .9f;
  v.voxelToPatient[2].z = 1.2f;
  const VolumeBox whole{{0, 0, 0}, v.dimensions};
  OrganVolume grid;
  grid.dimensions = v.dimensions;
  const auto count = unsigned(v.dimensions.x * v.dimensions.y * v.dimensions.z);
  v.original.resize(count);
  std::vector<uint8_t> reference(count), transition(count);
  for (unsigned i = 0; i < count; ++i) {
    const auto ijk = grid.coordinates(i);
    const auto p = glm::mat3(v.voxelToPatient) * glm::vec3(ijk - glm::ivec3(17, 16, 11));
    const bool rear = p.y >= 0;
    const auto center = rear ? glm::vec3(2, 4, 0) : glm::vec3(-2, -4, 0);
    const auto delta = p - center;
    const bool mass = glm::dot(delta, delta) <= 6.2f * 6.2f;
    reference[i] = mass ? (rear ? (p.y > 8.6f ? 3 : 1) : 2) : 0;
    const auto nearSeam = [&](float x) { return (p.x-x)*(p.x-x) + 16 + p.z*p.z < 6.2f*6.2f; };
    transition[i] = mass && std::abs(p.y) < 1.4f && nearSeam(2) && nearSeam(-2);
    const bool zeroBackground = glm::any(glm::lessThan(ijk, glm::ivec3(2))) ||
                                glm::any(glm::greaterThanEqual(ijk, v.dimensions - 2));
    v.original[i] = mass ? 100.f : zeroBackground ? 0.f : float(20 + 10 * (ijk.x / 12));
  }
  unsigned targetColumns = 0, occludedColumns = 0;
  for (int z = 0; z < v.dimensions.z; ++z) for (int x = 0; x < v.dimensions.x; ++x) {
    bool foreground = false, target = false;
    for (int y = 0; y < v.dimensions.y; ++y) {
      const auto label = reference[grid.index({x, y, z})];
      if (label == 2) foreground = true;
      if (label == 1 || label == 3) { target = true; break; }
    }
    targetColumns += target;
    occludedColumns += target && foreground;
  }
  require(occludedColumns > 0 && occludedColumns < targetColumns,
          "FLAIR fixture should have both occluded and unobstructed target columns");
  std::cout << "# flair target columns behind neighbor (+y): " << occludedColumns << '/' << targetColumns << '\n';

  const auto continuous = v.original;
  const auto calibration = calibrateResearchSeries(v, {}, true);
  const auto positive = grid.index({20, 21, 11}), negative = grid.index({14, 12, 11});
  require(continuous[positive] == 100.f && continuous[negative] == 100.f,
          "FLAIR interiors must share the same original signal");
  require(transition[grid.index({17, 16, 11})] && reference[grid.index({17, 15, 11})] == 2 &&
          reference[grid.index({17, 16, 11})] == 1, "Weakening the transition must connect the two interiors");
  for (const int drop : {65, 20, 0}) {
    for (unsigned i = 0; i < count; ++i)
      v.original[i] = transition[i] ? continuous[i] - float(drop) : continuous[i];
    const auto norm = calibrateResearchSeries(v, {}, true);
    require(norm.samples == calibration.samples && norm.iqr == calibration.iqr && norm.median == calibration.median,
            "FLAIR transition sweep changed calibration");
    const char *name = drop == 65 ? "flair_strong_transition" : drop == 20 ? "flair_weak_transition" : "flair_no_transition";
    const auto sweep = reportPhantomSweep(name, researchEdgeField(v, whole, norm), reference, positive, negative);
    if (drop > 0)
      require(!sweep.firstShared && sweep.peakNeighborLeak == 0,
              "The FLAIR contrast band should separate both interiors in the sampled sweep");
    else
      require(sweep.firstShared && *sweep.firstShared > 0 && sweep.peakNeighborLeak > 0,
              "The continuous FLAIR control should expose a first sampled leak after simplification");
  }
}

void navigation() {
  auto v = phantom();
  const float wells[]{15, 10, 0, 10, 40, 30, 12, 3, 10, 100, 98, 99, 100, 101, 102};
  for (unsigned i = 0; i < v.original.size(); ++i) v.original[i] = wells[i % 15];
  const VolumeBox box{{1, 1, 1}, {14, 4, 4}};
  const auto relief = researchAnalysisBox(v, box, {});
  const auto p = minimumBasins(relief, 0);
  BasinNavigation nav(p);
  const glm::ivec3 seed{2, 2, 2}, neighborSeed{7, 2, 2};
  const auto focus = nav.ownerAt(seed).value(), neighbor = nav.ownerAt(neighborSeed).value();
  require(nav.selectSource(seed) && nav.selected(focus) && nav.selectionSlice() == 1 &&
          !nav.selectSource({0, 2, 2}), "Native seed, ROI offset or support slice is wrong");
  const auto edge = nav.contacts(focus).at(0);
  nav.previewContact(edge);
  require(nav.neighbor() == neighbor && p.contacts[edge].bestSourceSlice == 1 &&
          nav.selected(focus) && !nav.selected(neighbor), "Preview mutated the focus or chose the wrong contact");
  nav.dismiss();
  require(!nav.neighbor() && nav.selection() == std::vector<unsigned>{focus}, "Reject removed the focus");
  nav.previewContact(edge);
  nav.accept();
  require(!nav.candidate() && nav.selection() == std::vector<unsigned>({focus, neighbor}), "Accept did not form a union");
  nav.undoAddition();
  require(nav.selection() == std::vector<unsigned>{focus} && !nav.selected(neighbor), "Undo changed the original support");
  nav.selectRegion(neighbor);
  const auto graphSelection = nav.selection();
  require(nav.selectSource(neighborSeed) && nav.selection() == graphSelection,
          "Graph and native point did not select the same basin");
}
void partition() {
  auto v = phantom();
  const VolumeBox whole{{0, 0, 0}, v.dimensions};
  const float wells[]{15, 10, 0, 10, 40, 30, 12, 3, 10, 100, 98, 99, 100, 101, 102};
  for (unsigned i = 0; i < v.original.size(); ++i) v.original[i] = wells[i % 15];
  const auto relief = researchAnalysisBox(v, whole, {});
  const auto deep = relief.index({2, 1, 1}), near = relief.index({7, 1, 1}), shallow = relief.index({10, 1, 1});
  const auto w0 = minimumBasins(relief, 0);
  require(w0.regions.size() == 3 && w0.owner[deep] != w0.owner[near] &&
          w0.owner[shallow] != w0.owner[near] && w0.owner[shallow] != w0.owner[deep],
          "W0 did not separate the three well interiors");
  require(w0.owner == minimumBasins(relief, 0).owner, "Plateau tie-breaking is not repeatable");
  const auto w = minimumBasins(relief, .05);
  require(w.threshold > 2 && w.threshold < 37 && w.regions.size() == 2 &&
          w.owner[deep] != w.owner[near] && w.owner[near] == w.owner[shallow],
          "Simplification did not eliminate only the shallow well");
  const auto leak = firstMarkedBasinLeak({w0, w}, near, shallow);
  require(leak && leak->step == 1 && std::binary_search(leak->added.begin(), leak->added.end(), shallow),
          "First sampled leak did not report the marked negative sample");
  require(!firstMarkedBasinLeak({w0, w}, deep, near), "Invented a leak between deep minima");
  std::vector<unsigned> coverage(relief.count, 0);
  unsigned regionId = 0;
  for (const auto &region : w0.regions) {
    require(region.bestSourceSlice == 0 && region.volumeMm3 == 9.0 * (region.end - region.begin),
            "Basin support volume or lowest-index slice is wrong");
    for (auto i = region.begin; i < region.end; ++i) {
      const auto voxel = w0.members.at(i);
      ++coverage.at(voxel);
      require(w0.owner[voxel] == regionId, "Membership and ownership disagree");
    }
    ++regionId;
  }
  require(std::all_of(coverage.begin(), coverage.end(), [](auto count) { return count == 1; }),
          "Basin support is not a partition");
  require(w0.contacts.size() == 2, "Expected only face adjacency between successive wells");
  const glm::dmat3 A(relief.voxelToPatient);
  for (const auto &edge : w0.contacts) {
    require(edge.bestSourceSlice == 0 && edge.faces.size() == 16 &&
            std::abs(edge.areaMm2 - 16 * glm::length(glm::cross(A[1], A[2]))) < 1e-10,
            "Basin interface slice, samples or physical area are wrong");
    for (const auto &[a, b] : edge.faces)
      require(b == a + 1 && w0.owner[a] != w0.owner[b], "Interface contains a non-contact");
  }
  std::fill(v.original.begin(), v.original.end(), 0);
  const auto constant = minimumBasins(researchAnalysisBox(v, whole, {}), .05);
  require(constant.zeroPercentileRange && constant.constantField && constant.owner.empty(),
          "A constant field must abstain");
}
} // namespace

int main() {
  try {
    physicalField();
    maskRoundTrip();
    if (!basinBackendAvailable()) return 77;
    partition();
    slabPhantom();
    std::cout << "phantom,q,threshold,basins,positive_min_source_id,negative_min_source_id,"
                 "target_hit,target_total,neighbor_leak,neighbor_total,tip_hit,tip_total,other_hit\n";
    subvoxelSlabPhantom();
    sacVesselPhantom();
    flairMassPhantom();
    navigation();
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
