#include "topology/medical/MedicalTopologyCache.hpp"
#include <openssl/evp.h>
#include <filesystem>
#include <fstream>
#include <future>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <unistd.h>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition) throw std::runtime_error(message);
}
struct Temporary {
  std::filesystem::path path;
  Temporary() {
    auto pattern = (std::filesystem::temp_directory_path() / "medical-cache-test-XXXXXX").string();
    std::vector<char> bytes(pattern.begin(), pattern.end()); bytes.push_back('\0');
    const auto root = mkdtemp(bytes.data());
    if (!root) throw std::runtime_error("Cannot create test directory");
    path = root;
  }
  ~Temporary() { std::error_code error; std::filesystem::remove_all(path, error); }
};
OrganVolume volume() {
  OrganVolume v;
  v.dimensions = {5, 3, 3};
  for (int z = 0; z < 3; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 5; ++x)
    v.density.push_back(y == 1 && z == 1 && (x == 1 || x == 3) ? 100 : 0);
  v.mask.assign(v.density.size(), 1);
  v.count = v.mask.size();
  v.setField(ScalarField::Hounsfield);
  return v;
}
void equal(const Graph &a, const Graph &b) {
  require(a.nodes.size() == b.nodes.size() && a.edges.size() == b.edges.size(), "Changed graph size");
  for (std::size_t i = 0; i < a.nodes.size(); ++i) {
    const auto &x = a.nodes[i], &y = b.nodes[i];
    require(x.position == y.position && x.label == y.label && x.interval == y.interval &&
        x.lower == y.lower && x.upper == y.upper && x.members == y.members, "Changed graph node");
  }
  for (std::size_t i = 0; i < a.edges.size(); ++i) {
    const auto &x = a.edges[i], &y = b.edges[i];
    require(x.from == y.from && x.to == y.to && x.path == y.path, "Changed graph edge");
  }
}
void regionsEqual(const std::vector<ContourRegion> &a, const std::vector<ContourRegion> &b) {
  require(a.size() == b.size(), "Changed owner count");
  for (std::size_t i = 0; i < a.size(); ++i)
    require(a[i].kind == b[i].kind && a[i].index == b[i].index, "Changed owner");
}
void equal(const CachedMedicalTopology &a, const CachedMedicalTopology &b) {
  equal(a.graph, b.graph);
  require(bool(a.segmentation) == bool(b.segmentation) &&
      bool(a.branches) == bool(b.branches), "Changed PL availability");
  if (!a.segmentation) return;
  const auto &x = *a.segmentation, &y = *b.segmentation;
  equal(x.graph, y.graph);
  require(x.field == y.field && x.dimensions == y.dimensions && x.corners == y.corners &&
      x.centers == y.centers && x.values == y.values && x.nodeVoxels == y.nodeVoxels &&
      x.arcVoxels == y.arcVoxels, "Changed retained PL data");
  regionsEqual(x.voxelRegions, y.voxelRegions); regionsEqual(x.vertexRegions, y.vertexRegions);
  for (auto p : {glm::vec3(0), glm::vec3(.25f, .5f, .75f), glm::vec3(2, 1, 1)}) {
    const auto m = x.sample(p), n = y.sample(p);
    require(m.value == n.value && m.region.kind == n.region.kind &&
        m.region.index == n.region.index, "Changed continuous PL lookup");
  }
  const auto &u = *a.branches, &v = *b.branches;
  require(u.arcBranch == v.arcBranch && u.nodeBranch == v.nodeBranch &&
      u.branches.size() == v.branches.size(), "Changed branch owners");
  for (std::size_t i = 0; i < u.branches.size(); ++i) {
    const auto &m = u.branches[i], &n = v.branches[i];
    require(m.parent == n.parent && m.depth == n.depth && m.extremum == n.extremum &&
        m.saddle == n.saddle && m.persistence == n.persistence && m.arcs == n.arcs, "Changed branch");
  }
}
std::vector<unsigned char> bytes(const std::filesystem::path &path) {
  std::ifstream in(path, std::ios::binary);
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}
void write(const std::filesystem::path &path, std::vector<unsigned char> data, bool resign = false) {
  if (resign) {
    unsigned size = 0;
    require(EVP_Digest(data.data(), data.size() - 32, data.data() + data.size() - 32,
        &size, EVP_sha256(), nullptr) == 1 && size == 32, "Cannot sign fixture");
  }
  std::ofstream out(path, std::ios::binary | std::ios::trunc);
  out.write(reinterpret_cast<const char *>(data.data()), data.size());
  require(bool(out), "Cannot write fixture");
}
} // namespace

int main() {
  try {
    Temporary root;
    const auto v = volume();
    for (auto field : {ScalarField::Hounsfield, ScalarField::SuperiorHeight}) {
      auto input = v; input.setField(field);
      for (int mode = 0; mode < 5; ++mode) {
        const auto algorithm = static_cast<MedicalTopologyMode>(mode);
        const auto directory = root.path / (std::to_string(int(field)) + "-" + std::to_string(mode));
        const auto cold = cachedMedicalTopology(input, field, algorithm, 8, .35f, directory);
        require(!cold.hit && cold.status == "Analysis cache: built and saved", "Cold analysis not saved");
        const auto warm = cachedMedicalTopology(input, field, algorithm, 8, .35f, directory);
        require(warm.hit, "Warm analysis missed");
        equal(cold, warm);
        const auto forced = cachedMedicalTopology(input, field, algorithm, 8, .35f, directory, true);
        require(!forced.hit, "Rebuild ignored"); equal(cold, forced);
        const auto disabled = cachedMedicalTopology(input, field, algorithm, 8, .35f);
        require(!disabled.hit && disabled.status == "Analysis cache: disabled", "Cache not disabled");
        equal(cold, disabled);
      }
    }
    const auto mapper = MedicalTopologyMode::Mapper;
    const auto dir = root.path / "identity";
    cachedMedicalTopology(v, ScalarField::Hounsfield, mapper, 8, .35f, dir);
    auto changed = v; changed.scalar[0] = 1;
    require(!cachedMedicalTopology(changed, ScalarField::Hounsfield, mapper, 8, .35f, dir).hit, "Stale scalar");
    changed = v; changed.mask[0] = 0; --changed.count;
    require(!cachedMedicalTopology(changed, ScalarField::Hounsfield, mapper, 8, .35f, dir).hit, "Stale mask");
    changed = v; changed.dimensions = {3, 5, 3};
    require(!cachedMedicalTopology(changed, ScalarField::Hounsfield, mapper, 8, .35f, dir).hit, "Stale dimensions");
    changed = v; ++changed.offset.x;
    require(!cachedMedicalTopology(changed, ScalarField::Hounsfield, mapper, 8, .35f, dir).hit, "Stale ROI");
    changed = v; changed.voxelToPatient[0][0] = 2;
    require(!cachedMedicalTopology(changed, ScalarField::Hounsfield, mapper, 8, .35f, dir).hit, "Stale affine");
    require(!cachedMedicalTopology(v, ScalarField::Hounsfield, mapper, 16, .35f, dir).hit, "Stale intervals");
    require(!cachedMedicalTopology(v, ScalarField::Hounsfield, mapper, 8, .2f, dir).hit, "Stale overlap");
    changed = v; changed.contextMask.assign(v.mask.size(), 1);
    require(cachedMedicalTopology(changed, ScalarField::Hounsfield, mapper, 8, .35f, dir).hit,
        "Display-only context invalidated topology");
    // Parameters irrelevant to merge trees must not cause pointless misses.
    const auto merge = MedicalTopologyMode::Merge;
    cachedMedicalTopology(v, ScalarField::Hounsfield, merge, 8, .35f, dir);
    require(cachedMedicalTopology(v, ScalarField::Hounsfield, merge, 16, .2f, dir).hit, "Irrelevant parameters keyed");

    const auto brokenDir = root.path / "broken";
    cachedMedicalTopology(v, ScalarField::Hounsfield, mapper, 8, .35f, brokenDir);
    const auto path = std::filesystem::directory_iterator(brokenDir)->path();
    const auto original = bytes(path);
    auto broken = original; broken[broken.size()/2] ^= 1; write(path, broken);
    require(!cachedMedicalTopology(v, ScalarField::Hounsfield, mapper, 8, .35f, brokenDir).hit, "Corruption accepted");
    write(path, {original.begin(), original.begin() + 10});
    require(!cachedMedicalTopology(v, ScalarField::Hounsfield, mapper, 8, .35f, brokenDir).hit, "Truncation accepted");
    broken = original; broken[0] ^= 1; write(path, broken, true);
    require(!cachedMedicalTopology(v, ScalarField::Hounsfield, mapper, 8, .35f, brokenDir).hit, "Obsolete version accepted");
    broken = original; broken[sizeof("topology-medical-analysis-v1")] ^= 1; write(path, broken, true);
    require(!cachedMedicalTopology(v, ScalarField::Hounsfield, mapper, 8, .35f, brokenDir).hit, "Wrong source accepted");
    broken = original;
    const auto countOffset = sizeof("topology-medical-analysis-v1") + 32;
    std::fill_n(broken.begin() + countOffset, 8, 255); write(path, broken, true);
    require(!cachedMedicalTopology(v, ScalarField::Hounsfield, mapper, 8, .35f, brokenDir).hit, "Unbounded allocation accepted");

    const auto blocked = root.path / "not-a-directory";
    write(blocked, {1});
    const auto fallback = cachedMedicalTopology(v, ScalarField::Hounsfield, mapper, 8, .35f, blocked);
    require(!fallback.hit && fallback.status.find("write failed") != std::string::npos, "Write failure not reported");
    equal(fallback, cachedMedicalTopology(v, ScalarField::Hounsfield, mapper, 8, .35f));
    const auto concurrent = root.path / "concurrent";
    const auto run = [&] { return cachedMedicalTopology(v, ScalarField::Hounsfield, mapper, 8, .35f, concurrent); };
    auto first = std::async(std::launch::async, run);
    auto second = std::async(std::launch::async, run);
    equal(first.get(), second.get());
    require(run().hit, "Concurrent writes left no valid entry");
    for (const auto &entry : std::filesystem::directory_iterator(concurrent))
      require(entry.path().extension() == ".topology", "Leaked temporary file");
    std::cout << "Medical topology cache invariants passed\n";
    return 0;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
