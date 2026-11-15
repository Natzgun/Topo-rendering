#include "topology/medical/VolumeTopology.hpp"
#include "topology/topology/GraphLayout.hpp"
#include <zlib.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
OrganVolume line(std::vector<float> values) {
  OrganVolume v;
  v.dimensions = {values.size(), 1, 1};
  v.density = std::move(values);
  v.mask.assign(v.density.size(), 1);
  v.count = static_cast<unsigned>(v.mask.size());
  v.sourceIds.resize(v.count);
  std::iota(v.sourceIds.begin(), v.sourceIds.end(), 0);
  v.setField(ScalarField::Hounsfield);
  return v;
}
unsigned components(const OrganVolume &v, float level, bool descending) {
  std::set<unsigned> left;
  for (unsigned i = 0; i < v.mask.size(); ++i)
    if (v.mask[i] && (descending ? v.scalar[i] >= level : v.scalar[i] <= level))
      left.insert(i);
  unsigned count = 0;
  while (!left.empty()) {
    ++count;
    std::vector<unsigned> queue{*left.begin()};
    left.erase(queue[0]);
    for (size_t i = 0; i < queue.size(); ++i)
      v.neighbors(queue[i], [&](unsigned n) {
        if (left.erase(n))
          queue.push_back(n);
      });
  }
  return count;
}
void checkForest(const OrganVolume &v, bool descending) {
  const auto tree = volumeMergeTree(v, descending);
  require(tree.cycleRank() == 0, "Merge/split output must be a forest");
  std::vector<int> owner(v.mask.size(), -1);
  std::vector<std::vector<unsigned>> adjacency(tree.nodes.size());
  for (const auto &edge : tree.edges) {
    adjacency[edge.from].push_back(edge.to);
    adjacency[edge.to].push_back(edge.from);
  }
  std::vector<unsigned> coverage(v.mask.size());
  for (unsigned nodeId = 0; nodeId < tree.nodes.size(); ++nodeId) {
    const auto &node = tree.nodes[nodeId];
    for (unsigned id : node.members) {
      require(id < v.mask.size() && v.mask[id], "Invalid merge ROI membership");
      require(v.scalar[id] >= node.lower && v.scalar[id] <= node.upper,
              "ROI outside branch range");
      ++coverage[id];
      if (owner[id] < 0) owner[id] = static_cast<int>(nodeId);
    }
  }
  for (unsigned i = 0; i < v.mask.size(); ++i)
    if (v.mask[i])
      require(coverage[i] > 0, "Lost merge ROI voxel");
  // Independently compare component counts at every threshold, including
  // plateaus.
  for (float value : v.scalar) {
    const auto active = [&](unsigned id) {
      return descending ? tree.nodes[id].position.y >= value
                        : tree.nodes[id].position.y <= value;
    };
    int count = 0;
    for (unsigned i = 0; i < tree.nodes.size(); ++i)
      count += active(i);
    for (const auto &edge : tree.edges)
      if (active(edge.from) && active(edge.to))
        --count;
    require(count == static_cast<int>(components(v, value, descending)),
            "Merge tree disagrees with brute-force filtration");
    // Equal beta0 alone could hide wrong branch ancestry. Compare the actual
    // partition: every pair of active voxels must connect in both or neither.
    const auto included = [&](unsigned id) {
      return v.mask[id] && (descending ? v.scalar[id] >= value : v.scalar[id] <= value);
    };
    for (unsigned seed = 0; seed < v.mask.size(); ++seed) {
      if (!included(seed)) continue;
      std::vector<uint8_t> voxels(v.mask.size()), nodes(tree.nodes.size());
      std::vector<unsigned> queue{seed};
      voxels[seed] = 1;
      for (size_t head = 0; head < queue.size(); ++head)
        v.neighbors(queue[head], [&](unsigned n) {
          if (included(n) && !voxels[n]) {
            voxels[n] = 1;
            queue.push_back(n);
          }
        });
      queue.assign(1, static_cast<unsigned>(owner[seed]));
      nodes[queue[0]] = 1;
      for (size_t head = 0; head < queue.size(); ++head)
        for (unsigned n : adjacency[queue[head]])
          if (active(n) && !nodes[n]) {
            nodes[n] = 1;
            queue.push_back(n);
          }
      for (unsigned id = 0; id < v.mask.size(); ++id)
        if (included(id))
          require(voxels[id] == nodes[owner[id]], "Merge tree changed component ancestry");
    }
  }
}
void checkMapper(const OrganVolume &v, int bands, float overlap) {
  const auto graph = volumeMapper(v, bands, overlap);
  std::vector<unsigned> coverage(v.mask.size());
  std::set<std::pair<unsigned, unsigned>> edges;
  for (const auto &edge : graph.edges)
    edges.emplace(std::minmax(edge.from, edge.to));
  for (const auto &node : graph.nodes) {
    std::set<unsigned> left(node.members.begin(), node.members.end());
    require(!left.empty(), "Empty Mapper cluster");
    for (unsigned id : node.members) {
      require(v.mask[id], "Mapper escaped organ mask");
      require(v.scalar[id] >= node.lower && v.scalar[id] <= node.upper,
              "Mapper escaped interval");
      ++coverage[id];
    }
    std::vector<unsigned> queue{*left.begin()};
    left.erase(queue[0]);
    for (size_t i = 0; i < queue.size(); ++i)
      v.neighbors(queue[i], [&](unsigned n) {
        if (left.erase(n))
          queue.push_back(n);
      });
    require(left.empty(), "Mapper cluster not face connected");
    // Connectivity alone is insufficient: each cluster must be maximal in
    // the full interval preimage, not an arbitrary connected subset.
    const std::set<unsigned> members(node.members.begin(), node.members.end());
    for (unsigned id : node.members)
      v.neighbors(id, [&](unsigned n) {
        if (v.scalar[n] >= node.lower && v.scalar[n] <= node.upper)
          require(members.count(n), "Mapper split an interval component");
      });
  }
  for (unsigned i = 0; i < v.mask.size(); ++i)
    if (v.mask[i])
      require(coverage[i] > 0, "Mapper cover missed voxel");
  for (unsigned a = 0; a < graph.nodes.size(); ++a)
    for (unsigned b = a + 1; b < graph.nodes.size(); ++b) {
      std::set<unsigned> aa(graph.nodes[a].members.begin(),
                            graph.nodes[a].members.end());
      bool shared = false;
      for (unsigned id : graph.nodes[b].members)
        shared |= aa.count(id) != 0;
      require(shared == (edges.count({a, b}) != 0),
              "Mapper nerve edge mismatch");
    }
}
void writeFixture(const std::filesystem::path &path, bool labels,
                  bool shifted = false, bool truncated = false, int labelValue = 1) {
  std::array<unsigned char, 352> h{};
  const auto put = [&](auto value, unsigned offset) {
    std::memcpy(h.data() + offset, &value, sizeof(value));
  };
  put(int32_t{348}, 0);
  put(int16_t{3}, 40);
  for (int a = 0; a < 3; ++a)
    put(int16_t{3}, 42 + a * 2);
  put(int16_t{4}, 70);
  put(int16_t{16}, 72);
  put(352.f, 108);
  put(labels ? float(labelValue) / 65535.f : 1.f, 112);
  put(labels ? float(labelValue) * 32768.f / 65535.f : -1024.f, 116);
  h[123] = 2;
  put(int16_t{1}, 254);
  put(-0.7f, 280);
  put(0.7f, 300);
  put(5.f, 320);
  put(shifted ? 12.f : 10.f, 292);
  put(-20.f, 308);
  put(-100.f, 324);
  std::memcpy(h.data() + 344, "n+1\0", 4);
  gzFile file = gzopen(path.string().c_str(), "wb");
  require(file, "Cannot create fixture");
  gzwrite(file, h.data(), h.size());
  if (!truncated)
    for (int i = 0; i < 27; ++i) {
      const int16_t value = labels ? (i == 13 ? 32767 : -32768) : 1024 + i;
      gzwrite(file, &value, sizeof(value));
    }
  gzclose(file);
  // Exercise the same parser assertions with either the repository's case 0
  // or the user's current case 8, without changing their loader selection.
  if (path.filename() == "volume-0.nii.gz" || path.filename() == "labels-0.nii.gz") {
    const auto selected = path.filename() == "volume-0.nii.gz" ? "volume-8.nii.gz" : "labels-8.nii.gz";
    std::filesystem::copy_file(path, path.parent_path() / selected,
                              std::filesystem::copy_options::overwrite_existing);
  }
}
void niftiTests() {
  auto dir =
      std::filesystem::temp_directory_path() / "topology-nifti-test-XXXXXX";
  std::string pattern = dir.string();
  char *created = mkdtemp(pattern.data());
  require(created, "Cannot create test directory");
  dir = created;
  struct Cleanup {
    std::filesystem::path path;
    ~Cleanup() { std::filesystem::remove_all(path); }
  } cleanup{dir};
  writeFixture(dir / "volume-0.nii.gz", false);
  writeFixture(dir / "labels-0.nii.gz", true);
  const auto source = loadMedicalVolume(dir.string());
  require(source.caseNumber == 8 && availableMedicalCases(dir.string()) == std::vector<int>({0, 8}) &&
      loadMedicalVolume(dir.string(), 0).caseNumber == 0,
          "Automatic case discovery failed");
  require(source.organs == std::vector<int>{1},
          "Decoded label classes incorrect");
  require(source.density[13] == 13 && source.labels[13] == 1 &&
              source.labels[0] == 0,
          "NIfTI scaling failed");
  auto v = cropOrgan(source, 1, ScalarField::SuperiorHeight);
  require(v.count == 1 && v.scalar[13] == -95,
          "Height must use patient-space millimetres");
  require(v.sourceIds[13] == 13 && v.density[13] == 13,
          "Crop lost source provenance");
  v.setField(ScalarField::Hounsfield);
  require(v.scalar[13] == 13, "HU switch failed");
  bool rejected = false;
  writeFixture(dir / "labels-0.nii.gz", true, true);
  try {
    loadMedicalVolume(dir.string());
  } catch (const std::exception &) {
    rejected = true;
  }
  require(rejected, "Misaligned label affine accepted");
  rejected = false;
  writeFixture(dir / "labels-0.nii.gz", true, false, true);
  try {
    loadMedicalVolume(dir.string());
  } catch (const std::exception &) {
    rejected = true;
  }
  require(rejected, "Truncated NIfTI accepted");

  const auto list = dir / "LiST";
  std::filesystem::create_directories(list / "volume");
  std::filesystem::create_directories(list / "segmentations");
  const auto uncompressFixture = [](const auto &input, const auto &output) {
    gzFile file = gzopen(input.string().c_str(), "rb");
    require(file, "Cannot open compressed fixture");
    std::ofstream out(output, std::ios::binary);
    std::array<char, 512> buffer{};
    int n = 0;
    while ((n = gzread(file, buffer.data(), buffer.size())) > 0)
      out.write(buffer.data(), n);
    gzclose(file);
    require(n == 0 && out.good(), "Cannot write uncompressed fixture");
  };
  writeFixture(dir / "volume-0.nii.gz", false);
  writeFixture(dir / "labels-0.nii.gz", true, false, false, 2);
  uncompressFixture(dir / "volume-0.nii.gz", list / "volume/volume-8.nii");
  uncompressFixture(dir / "labels-0.nii.gz", list / "segmentations/segmentation-8.nii");
  const auto tumor = loadMedicalVolume(list.string());
  uncompressFixture(dir / "volume-0.nii.gz", list / "volume/volume-9.nii");
  uncompressFixture(dir / "labels-0.nii.gz", list / "segmentations/segmentation-9.nii");
  const auto caseNine = loadMedicalVolume(list.string(), 9);
  require(caseNine.caseNumber == 9 && caseNine.ctFile.find("volume-9.nii") != std::string::npos &&
      availableMedicalCases(list.string()) == std::vector<int>({8, 9}) &&
      loadMedicalVolume(list.string()).caseNumber == 8, "Explicit/automatic multi-case selection failed");
  bool missingCase = false;
  try { loadMedicalVolume(list.string(), 10); } catch (const std::exception &) { missingCase = true; }
  require(missingCase, "Missing explicit case silently fell back to another patient");
  require(tumor.listSegmentation && tumor.organs == std::vector<int>{2} &&
              tumor.labels[13] == 2 && tumor.density[13] == 13 &&
              std::string(organName(tumor, 2)) == "Tumor" &&
              std::string(organName(source, 2)) == "Bladder",
          "LiST labels, HU or dataset-specific names incorrect");
  require(cropOrgan(tumor, 2, ScalarField::Hounsfield).count == 1,
          "LiST tumor mask did not reach rendering crop");
  auto mixed = tumor;
  mixed.labels[0] = 1;
  const auto context = cropOrgan(mixed, 2, ScalarField::Hounsfield, 1);
  require(context.count == 1 && context.mask[13] == 1 && context.mask[0] == 0 &&
              context.contextMask[0] == 1 && context.contextMask[13] == 0 &&
              context.sourceIds[13] == 13 && mixed.labels[0] == 1,
          "Liver context must not enter the tumor topology mask or alter source labels");
  const auto forest = volumeMergeTree(context, false);
  unsigned members = 0;
  for (const auto &node : forest.nodes) members += node.members.size();
  require(members == 1, "Liver context entered the tumor merge tree");
  writeFixture(dir / "labels-0.nii.gz", true, true, false, 2);
  uncompressFixture(dir / "labels-0.nii.gz", list / "segmentations/segmentation-8.nii");
  rejected = false;
  try { loadMedicalVolume(list.string()); } catch (const std::exception &) { rejected = true; }
  require(rejected, "Misaligned LiST segmentation accepted");
  writeFixture(dir / "labels-0.nii.gz", true, false, false, 3);
  uncompressFixture(dir / "labels-0.nii.gz", list / "segmentations/segmentation-8.nii");
  rejected = false;
  try { loadMedicalVolume(list.string()); } catch (const std::exception &) { rejected = true; }
  require(rejected, "Unsupported LiST label accepted");
}
} // namespace
int main(int argc, char **argv) {
  try {
    niftiTests();
    for (auto values : {std::vector<float>{0, 4, 1, 3, 2},
                        {2, 2, 2, 2},
                        {0, 1, 1, 0},
                        {4, 0, 4, 0, 4},
                        {0, 0.1f, 0.2f, 0.3f, 0.4f}}) {
      auto v = line(values);
      checkForest(v, false);
      checkForest(v, true);
      checkMapper(v, 4, 0.35f);
      const auto bands = volumeBandGraph(v, 4);
      size_t count = 0;
      for (const auto &n : bands.nodes)
        count += n.members.size();
      require(count == v.count, "Band quotient is not a partition");
    }
    auto disconnected = line({0, 1, 0, 1, 0});
    disconnected.mask[2] = 0;
    --disconnected.count;
    checkForest(disconnected, false);
    checkForest(disconnected, true);
    require(volumeMergeTree(disconnected).componentCount() == 2,
            "Disconnected organs must remain a forest");
    // Diagonal contact must not silently introduce 26-neighbor connectivity.
    auto diagonal = line({0, 1, 1, 0});
    diagonal.dimensions = {2, 2, 1};
    diagonal.mask = {1, 0, 0, 1};
    diagonal.count = 2;
    require(volumeMergeTree(diagonal).componentCount() == 2,
            "Unexpected diagonal connectivity");
    // Exhaustive small plateaus exercise several simultaneous merge events.
    for (unsigned code = 0; code < 243; ++code) {
      unsigned value = code;
      std::vector<float> values(5);
      for (float &x : values) {
        x = value % 3;
        value /= 3;
      }
      checkForest(line(values), false);
      checkForest(line(values), true);
    }
    for (unsigned code = 0; code < 729; ++code) {
      unsigned value = code;
      std::vector<float> values(6);
      for (float &x : values) {
        x = value % 3;
        value /= 3;
      }
      auto grid = line(values);
      grid.dimensions = {3, 2, 1};
      checkForest(grid, false);
      checkForest(grid, true);
      checkMapper(grid, 4, 0.35f);
    }
    // A band quotient can create a cycle on a filled, contractible square.
    // Never interpret its graph cycle rank as a measured anatomical tunnel.
    auto square = line({0, 1, 3, 2});
    square.dimensions = {2, 2, 1};
    require(volumeBandGraph(square, 4).cycleRank() == 1,
            "Band-preview counterexample changed; revisit its documented limits");
    checkForest(square, false);
    checkForest(square, true);
    // Mapper on sampled vertices need not preserve connectivity across an
    // edge whose endpoints never share a cover interval.
    const auto jump = line({0, 10});
    require(volumeMapper(jump, 4, .35f).componentCount() == 2 &&
                volumeMergeTree(jump).componentCount() == 1,
            "Sampled Mapper connectivity must not be confused with domain connectivity");
    unsigned random = 17;
    for (unsigned trial = 0; trial < 64; ++trial) {
      auto grid = line(std::vector<float>(18));
      grid.dimensions = {3, 3, 2};
      grid.count = 0;
      for (unsigned i = 0; i < grid.mask.size(); ++i) {
        random = 1664525u * random + 1013904223u;
        grid.density[i] = (random >> 16) % 4;
        grid.mask[i] = i == 0 || (random >> 24) % 3 != 0;
        grid.count += grid.mask[i];
      }
      grid.setField(ScalarField::Hounsfield);
      checkForest(grid, false);
      checkForest(grid, true);
      checkMapper(grid, 4, .35f);
    }
    {
      Graph graph;
      for (unsigned i = 0; i < 200; ++i) {
        GraphNode node;
        node.position = {0, static_cast<float>(i % 5)};
        node.members = {i};
        graph.nodes.push_back(node);
        if (i)
          graph.edges.push_back({i - 1, i, {}});
      }
      const auto layout = graphLayout3D(graph, 0, 4);
      require(layout == graphLayout3D(graph, 0, 4),
              "3D layout must be deterministic");
      require(layout.size() == graph.nodes.size(), "3D layout lost node IDs");
      for (unsigned i = 0; i < layout.size(); ++i) {
        require(std::isfinite(layout[i].x) && std::isfinite(layout[i].z),
                "Nonfinite 3D layout");
        require(std::abs(layout[i].y -
                         (3 * graph.nodes[i].position.y / 4 - 1.5f)) < 1e-6f,
                "Layout altered scalar height");
        require(graph.nodes[i].members == std::vector<unsigned>{i},
                "Layout altered ROI membership");
      }
      require(glm::length(layout[0] - layout[5]) > 0.01f,
              "Same-height nodes collapsed");
      require(graphLayout3D({}, 0, 0).empty(), "Empty layout failed");
      require(pickGraphNode({{0, 0, 0.5f}, {0, 0, -0.5f}}, glm::mat4(1),
                            {200, 200}, {100, 100}) == 1,
              "Picking must choose the front overlapping node");
      require(pickGraphNode({{0, 0, 2}}, glm::mat4(1), {200, 200},
                            {100, 100}) == -1,
              "Picking selected a clipped node");
      require(pickGraphNode({{0, 0, 0}}, glm::mat4(1), {200, 200}, {20, 20}) ==
                  -1,
              "Background picking must clear selection");
      const auto flat = graphLayout2D(graph);
      require(flat == graphLayout2D(graph), "2D layout must be deterministic");
      for (unsigned i = 0; i < flat.size(); ++i) {
        require(flat[i].y == graph.nodes[i].position.y,
                "2D layout changed scalar value");
        require(std::isfinite(flat[i].x) && std::abs(flat[i].x) <= 1.001f,
                "2D layout outside fitted range");
      }
      require(flat[0].x != flat[5].x, "Same-level 2D nodes overlap");
      require(graphLayout2D({}).empty(), "Empty 2D layout failed");
      const auto edgeCount = graph.edges.size();
      graph.edges.push_back({0, 199, {}});
      graph.edges.push_back({0, 199, {}});
      const int cycles = graph.cycleRank();
      graphLayout2D(graph);
      require(graph.edges.size() == edgeCount + 2 &&
                  graph.cycleRank() == cycles,
              "2D layout removed cycles or parallel edges");

      Graph fork;
      for (float y : {0.f, 1.f, 1.f, 2.f, 2.f, 2.f, 2.f}) {
        GraphNode node;
        node.position.y = y;
        fork.nodes.push_back(node);
      }
      for (auto pair : {std::pair<unsigned, unsigned>{0, 1},
                        {0, 2},
                        {1, 3},
                        {1, 4},
                        {2, 5},
                        {2, 6}})
        fork.edges.push_back({pair.first, pair.second, {}});
      const auto branches = graphLayout2D(fork);
      require(std::max(branches[3].x, branches[4].x) <
                      std::min(branches[5].x, branches[6].x) ||
                  std::max(branches[5].x, branches[6].x) <
                      std::min(branches[3].x, branches[4].x),
              "Tree subtree lanes interleave");

      GraphView2D view;
      const glm::vec2 size(640, 400), cursor(440, 150);
      const auto anchor = view.position(cursor, size, -100, 200);
      view.zoomAt(3, cursor, size);
      require(glm::length(view.position(cursor, size, -100, 200) - anchor) <
                  0.001f,
              "2D zoom did not preserve cursor anchor");
      const auto before = view.position({320, 200}, size, -100, 200);
      view.pan({32, 20}, size);
      require(glm::length(view.position({352, 220}, size, -100, 200) - before) <
                  0.001f,
              "2D panning disagrees with picking transform");
      view.focus({0.6f, 30}, -100, 200);
      require(glm::length(view.position(size * 0.5f, size, -100, 200) -
                          glm::vec2(0.6f, 30)) < 0.001f,
              "Focus did not center selected ROI");
      view.zoomAt(1e9f, cursor, size);
      require(view.zoom == 128, "2D zoom upper limit failed");
      view.zoomAt(1e-9f, cursor, size);
      require(view.zoom == 1, "2D zoom lower limit failed");
      require(std::isfinite(view.bounds(4, 4).z),
              "Constant scalar view is not finite");
      view.zoom = 128;
      const auto constantBounds = view.bounds(200, 200);
      require(constantBounds.w > constantBounds.z,
              "Constant field collapsed at maximum zoom");
    }
    if (argc == 2) {
      const auto source = loadMedicalVolume(argv[1]);
      require(source.organs.size() == 5,
              "Expected five organs in local case 0");
      for (int label : source.organs) {
        const auto organ = cropOrgan(source, label, ScalarField::Hounsfield);
        for (unsigned i = 0; i < organ.mask.size(); ++i)
          if (organ.mask[i]) {
            require(source.labels.at(organ.sourceIds[i]) == label,
                    "Native ROI source label mismatch");
            require(source.density.at(organ.sourceIds[i]) == organ.density[i],
                    "Native HU mismatch");
            const auto src = organ.coordinates(i) + organ.offset;
            const auto a = source.voxelToPatient * glm::vec4(glm::vec3(src), 1);
            const auto b = organ.voxelToPatient *
                           glm::vec4(glm::vec3(organ.coordinates(i)), 1);
            require(glm::length(a - b) < 0.001f,
                    "Crop changed physical coordinates");
          }
        std::cout << organName(label) << ": " << organ.count
                  << " native voxels verified\n";
      }
    }
    std::cout << "PASS NIfTI, source provenance, Mapper nerve, merge/split "
                 "plateaus and forests\n";
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "FAIL: " << e.what() << '\n';
    return 1;
  }
}
