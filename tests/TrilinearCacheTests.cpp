#include "topology/medical/TrilinearCache.hpp"
#include <openssl/evp.h>
#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <future>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <vector>
#include <unistd.h>

using namespace topology;
namespace {
void require(bool value, const char *message) {
  if (!value) throw std::runtime_error(message);
}
struct Temporary {
  std::filesystem::path path;
  Temporary() {
    auto name = (std::filesystem::temp_directory_path() / "topology-cache-XXXXXX").string();
    if (!mkdtemp(name.data())) throw std::runtime_error("Cannot create test directory");
    path = name;
  }
  ~Temporary() { std::error_code error; std::filesystem::remove_all(path, error); }
};
void equal(const TrilinearContourTree &a, const TrilinearContourTree &b) {
  require(a.nodes.size() == b.nodes.size() && a.arcs.size() == b.arcs.size() &&
              a.lookupParent == b.lookupParent && a.lookupParentArc == b.lookupParentArc &&
              a.lookupDepth == b.lookupDepth && a.lookupJump == b.lookupJump && a.complex.cuts == b.complex.cuts &&
              a.vertexRegions.size() == b.vertexRegions.size(), "Cache changed tree structure");
  for (std::size_t i = 0; i < a.nodes.size(); ++i) {
    const auto &x = a.nodes[i], &y = b.nodes[i];
    require(x.value.a == y.value.a && x.value.b == y.value.b && x.value.d == y.value.d &&
                x.batch == y.batch && x.anchor == y.anchor, "Cache rounded an exact critical value");
  }
  for (std::size_t i = 0; i < a.arcs.size(); ++i)
    require(a.arcs[i].from == b.arcs[i].from && a.arcs[i].to == b.arcs[i].to, "Cache changed arcs");
  for (std::size_t i = 0; i < a.vertexRegions.size(); ++i)
    require(a.vertexRegions[i].kind == b.vertexRegions[i].kind &&
                a.vertexRegions[i].index == b.vertexRegions[i].index, "Cache changed native ownership");
  for (const glm::dvec3 p : {glm::dvec3(0), glm::dvec3(.25, .5, .75), glm::dvec3(1)}) {
    const auto x = trilinearProductionSample(a, p), y = trilinearProductionSample(b, p);
    require(x.value == y.value && x.region.kind == y.region.kind && x.region.index == y.region.index,
            "Restored cache lookup differs from exact construction");
  }
}
std::vector<unsigned char> bytes(const std::filesystem::path &path) {
  std::ifstream file(path, std::ios::binary);
  return {std::istreambuf_iterator<char>(file), {}};
}
void write(const std::filesystem::path &path, std::vector<unsigned char> data, bool resign = false) {
  if (resign) {
    unsigned length = 0;
    require(EVP_Digest(data.data(), data.size() - 32, data.data() + data.size() - 32,
                       &length, EVP_sha256(), nullptr) == 1 && length == 32, "Cannot sign test fixture");
  }
  std::ofstream file(path, std::ios::binary | std::ios::trunc);
  file.write(reinterpret_cast<const char *>(data.data()), data.size());
}
} // namespace
int main() {
  try {
    Temporary root;
    MedicalVolume source;
    source.dimensions = {5, 3, 3};
    for (int z = 0; z < 3; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 5; ++x)
      source.density.push_back(y == 1 && z == 1 && (x == 1 || x == 3) ? 100 : 0);
    bool cells = false;
    TrilinearBuildOptions options;
    options.progress = [&](auto p) { cells |= p.stage == TrilinearBuildStage::Cells; };
    const auto cold = cachedTrilinearProductionTree(source, root.path, options);
    require(!cold.hit && cells && cold.status == "Tree cache: built and saved", "Cold tree was not saved");
    const auto path = std::filesystem::directory_iterator(root.path)->path();
    const auto original = bytes(path);
    auto copy = source;
    cells = false;
    const auto warm = cachedTrilinearProductionTree(copy, root.path, options);
    require(warm.hit && !cells && warm.tree.nativeSource == &copy, "Cache hit rebuilt cells or retained an old pointer");
    equal(cold.tree, warm.tree);
    copy.labels.assign(copy.density.size(), 1);
    require(cachedTrilinearProductionTree(copy, root.path).hit, "Annotation-only change invalidated scalar tree");
    require(!cachedTrilinearProductionTree(source, root.path, options, true).hit, "Force rebuild was ignored");
    auto changed = source;
    changed.density[0] = 1;
    require(!cachedTrilinearProductionTree(changed, root.path).hit, "Changed HU reused stale tree");
    changed = source; changed.voxelToPatient[3][0] = 20;
    require(!cachedTrilinearProductionTree(changed, root.path).hit, "Changed ROI offset reused stale entry");
    changed = source; changed.dimensions = {3, 5, 3};
    require(!cachedTrilinearProductionTree(changed, root.path).hit, "Changed dimensions reused stale entry");
    auto broken = original;
    broken[broken.size()/2] ^= 1;
    write(path, broken);
    require(!cachedTrilinearProductionTree(source, root.path).hit, "Corrupt checksum was accepted");
    write(path, {original.begin(), original.begin() + 10});
    require(!cachedTrilinearProductionTree(source, root.path).hit, "Truncated tree was accepted");
    broken = original; broken[0] ^= 1; write(path, broken, true);
    require(!cachedTrilinearProductionTree(source, root.path).hit, "Obsolete cache version was accepted");
    broken = original;
    const std::size_t magic = sizeof("topology-trilinear-production-v1");
    broken[magic] ^= 1; write(path, broken, true);
    require(!cachedTrilinearProductionTree(source, root.path).hit, "Mismatched cache key was accepted");
    broken = original;
    std::fill_n(broken.begin() + magic + 32, 8, 255); write(path, broken, true);
    require(!cachedTrilinearProductionTree(source, root.path).hit, "Hostile allocation count was accepted");
    broken = original;
    std::fill_n(broken.end() - 32 - 4, 4, 255); write(path, broken, true);
    require(!cachedTrilinearProductionTree(source, root.path).hit, "Out-of-range cached owner was accepted");
    std::ofstream(root.path / "blocked").put('x');
    const auto blocked = cachedTrilinearProductionTree(source, root.path / "blocked" / "cache");
    require(!blocked.hit && blocked.tree.nodes.size() == cold.tree.nodes.size() &&
                blocked.status.find("failed") != std::string::npos, "Cache I/O failure blocked analysis");
    require(cachedTrilinearProductionTree(source, {}).status == "Tree cache: disabled", "Empty cache directory was not disabled");
    for (const auto stage : {TrilinearBuildStage::CacheKey, TrilinearBuildStage::CacheRead,
                            TrilinearBuildStage::CacheWrite, TrilinearBuildStage::Cells}) {
      bool cancel = false, caught = false;
      auto cancelled = options;
      cancelled.cancelled = [&] { return cancel; };
      cancelled.progress = [&](auto p) { if (p.stage == stage) cancel = true; };
      try { cachedTrilinearProductionTree(source, root.path, cancelled,
                stage == TrilinearBuildStage::CacheWrite || stage == TrilinearBuildStage::Cells); }
      catch (const TrilinearBuildCancelled &) { caught = true; }
      require(caught && bytes(path) == original, "Cancellation lost a valid cache or failed to propagate");
    }
    for (const auto &entry : std::filesystem::directory_iterator(root.path))
      require(entry.path().filename().string().find(".tmp.") == std::string::npos, "Incomplete cache file leaked");
    std::vector<std::future<TrilinearCachedTree>> jobs;
    for (int i = 0; i < 3; ++i)
      jobs.push_back(std::async(std::launch::async, [&] { return cachedTrilinearProductionTree(source, root.path, {}, true); }));
    for (auto &job : jobs) equal(cold.tree, job.get().tree);
    require(cachedTrilinearProductionTree(source, root.path).hit, "Concurrent writers produced an invalid cache");
    bool radical = false;
    for (unsigned seed = 0; seed < 16; ++seed) {
      MedicalVolume v;
      v.dimensions = {3, 3, 3};
      unsigned random = 1847 + seed*83;
      for (int i = 0; i < 27; ++i) {
        random = random*1664525u + 1013904223u;
        v.density.push_back(float(int((random >> 16) % 7) - 3) / 8);
      }
      const auto a = cachedTrilinearProductionTree(v, root.path);
      const auto b = cachedTrilinearProductionTree(v, root.path);
      require(b.hit, "Fractional-field tree was not reusable");
      equal(a.tree, b.tree);
      for (const auto &node : a.tree.nodes) radical |= node.value.b != 0 && node.value.d != 0;
    }
    require(radical, "Cache corpus did not exercise exact radical critical heights");
    source.dimensions = {3, 3, 3}; source.density.assign(27, -1024);
    const auto a = cachedTrilinearProductionTree(source, root.path);
    const auto b = cachedTrilinearProductionTree(source, root.path);
    require(b.hit && b.tree.nodes.size() == 1, "Constant plateau cache failed");
    equal(a.tree, b.tree);
    MedicalVolume chain;
    chain.dimensions = {4098, 2, 2};
    for (int z = 0; z < 2; ++z) for (int y = 0; y < 2; ++y) for (int x = 0; x < 4098; ++x)
      chain.density.push_back(float(x));
    const auto chainCold = cachedTrilinearProductionTree(chain, root.path);
    const auto chainWarm = cachedTrilinearProductionTree(chain, root.path);
    require(chainWarm.hit, "Multi-block ownership cache was not reusable");
    equal(chainCold.tree, chainWarm.tree);
    std::cout << "PASS exact tree cache, invalidation, corruption, cancellation and atomic writes\n";
  } catch (const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
}
