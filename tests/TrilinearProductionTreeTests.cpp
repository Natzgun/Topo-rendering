#include "topology/medical/TrilinearContourTree.hpp"
#include "../src/medical/TrilinearExact.hpp"
#include "../src/medical/TrilinearPagedVector.hpp"
#include <algorithm>
#include <iostream>
#include <map>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition) throw std::runtime_error(message);
}
void check(const MedicalVolume &source, bool lookup = false) {
  const auto production = trilinearProductionTree(source);
  const auto reference = trilinearContourTree(TrilinearField(source));
  require(production.nodes.size() == reference.nodes.size() && production.arcs.size() == reference.arcs.size(),
          "Production and reference reduced contour tree sizes disagree");
  require(production.complex.vertexNodes.empty() && production.complex.nodes.empty() &&
              production.complex.heights.empty() && production.complex.cuts.size() == 2,
          "Production construction materialized reference event bands");
  std::vector<unsigned> aDegree(production.nodes.size()), bDegree(reference.nodes.size());
  for (const auto &arc : production.arcs) { ++aDegree[arc.from]; ++aDegree[arc.to]; }
  for (const auto &arc : reference.arcs) { ++bDegree[arc.from]; ++bDegree[arc.to]; }
  const auto signatures = [](const auto &tree, const auto &degrees) {
    std::vector<std::pair<TrilinearCriticalValue, unsigned>> result;
    for (unsigned i = 0; i < tree.nodes.size(); ++i) result.emplace_back(tree.nodes[i].value, degrees[i]);
    std::sort(result.begin(), result.end(), [](const auto &a, const auto &b) {
      const int sign = compareTrilinearCriticalValues(a.first, b.first);
      return sign ? sign < 0 : a.second < b.second;
    });
    return result;
  };
  const auto a = signatures(production, aDegree), b = signatures(reference, bDegree);
  for (unsigned i = 0; i < a.size(); ++i)
    require(compareTrilinearCriticalValues(a[i].first, b[i].first) == 0 && a[i].second == b[i].second,
            "Production and reference critical node signatures disagree");
  std::map<std::pair<int, unsigned>, std::pair<int, unsigned>> forward, backward;
  for (unsigned i = 0; i < source.density.size(); ++i) {
    const auto x = production.vertexRegions[i], y = reference.vertexRegions[i];
    const auto from = std::make_pair(int(x.kind), x.index), to = std::make_pair(int(y.kind), y.index);
    require(x.kind == y.kind && x.kind != ContourRegion::Kind::Outside,
            "Production and reference native ownership kinds disagree");
    const auto p = forward.emplace(from, to), q = backward.emplace(to, from);
    require((p.second || p.first->second == to) && (q.second || q.first->second == from),
            "Production and reference native contour ownership partitions disagree");
  }
  for (unsigned cut = 1; cut + 1 < reference.complex.cuts.size(); ++cut) {
    const TrilinearCriticalValue level{reference.complex.cuts[cut], 0, 0};
    unsigned crossings = 0;
    for (const auto &arc : production.arcs)
      crossings += compareTrilinearCriticalValues(production.nodes[arc.from].value, level) < 0 &&
                   compareTrilinearCriticalValues(level, production.nodes[arc.to].value) < 0;
    const auto exact = trilinearBandComponents(TrilinearField(source), level.a, level.a);
    require(crossings == exact.count, "Production arcs disagree with exact global isosurface components");
  }
  if (lookup) for (int z = 1; z < 4; ++z) for (int y = 1; y < 4; ++y) for (int x = 1; x < 4; ++x) {
    const glm::dvec3 position = glm::dvec3(x, y, z)*glm::dvec3(source.dimensions - 1)/4.;
    const auto p = trilinearProductionSample(production, position);
    const auto q = trilinearTreeSample(reference, TrilinearField(source), position);
    require(p.value == q.value && p.region.kind == q.region.kind,
            "Algorithm 1 production lookup disagrees with exact band lookup");
    const auto from = std::make_pair(int(p.region.kind), p.region.index);
    const auto to = std::make_pair(int(q.region.kind), q.region.index);
    const auto a = forward.emplace(from, to), b = backward.emplace(to, from);
    require((a.second || a.first->second == to) && (b.second || b.first->second == from),
            "Continuous production/reference contour partitions disagree");
  }
  require(trilinearProductionSample(production, {-1, 0, 0}).region.kind == ContourRegion::Kind::Outside,
          "Production lookup extrapolated outside the native CT box");
}
} // namespace
int main() {
  try {
    detail::TrilinearPagedVector<unsigned, 4> pages;
    pages.push_back(0);
    const auto *firstAddress = &pages[0];
    for (unsigned i = 1; i < 5000; ++i) pages.push_back(i);
    require(firstAddress == &pages[0], "Paged graph growth moved an existing payload block");
    for (unsigned i = 0; i < 5000; ++i) require(pages.at(i) == i, "Paged graph indexing lost an entry");
    for (unsigned code = 0; code < 256; ++code) {
      MedicalVolume source; source.dimensions = {2, 2, 2};
      for (unsigned i = 0; i < 8; ++i) source.density.push_back((code >> i) & 1);
      check(source, code % 31 == 0);
    }
    for (int axis = 0; axis < 3; ++axis) for (unsigned seed = 0; seed < 8; ++seed) {
      MedicalVolume source; source.dimensions = {2, 2, 2}; source.dimensions[axis] = 3;
      unsigned state = 1847u + seed*83u;
      for (unsigned i = 0; i < 12; ++i) {
        state = state*1664525u + 1013904223u;
        source.density.push_back(int((state >> 16) % 7) - 3);
      }
      check(source, seed == 0);
    }
    MedicalVolume constant; constant.dimensions = {3, 3, 3}; constant.density.assign(27, -1024);
    check(constant);
    // Explicit discriminants in addition to the binary/random corpus.
    // f=(x-.5)(y-.5)+z/16 has two face-saddle values, 0 and 1/16.
    // Its central open zone contains no native corner, yet contains p=(.5,.5,.5).
    MedicalVolume face;
    face.dimensions = {2, 2, 2};
    MedicalVolume body = face;
    for (int z = 0; z < 2; ++z) for (int y = 0; y < 2; ++y) for (int x = 0; x < 2; ++x) {
      const glm::dvec3 p = glm::dvec3(x, y, z) - .5;
      face.density.push_back(float(p.x*p.y + double(z)/16));
      // Interior saddles at p=(+/-sqrt(1/8),+/-sqrt(1/8),+/-sqrt(1/8)).
      body.density.push_back(float(p.x*p.y*p.z - (p.x + p.y + p.z)/8));
    }
    check(face, true);
    check(body, true);
    const auto faceTree = trilinearProductionTree(face);
    const auto noCorner = trilinearProductionSample(faceTree, {.5, .5, .5});
    require(noCorner.value == TrilinearRational(1, 32) &&
                noCorner.region.kind == ContourRegion::Kind::Arc,
            "Face-saddle continuous zone lost its exact scalar/arc");
    for (const auto &native : faceTree.vertexRegions)
      require(native.kind != noCorner.region.kind || native.index != noCorner.region.index,
              "Vertex-free fixture no longer discriminates nearest-voxel ownership");
    for (const auto &source : {face, body}) {
      const auto tree = trilinearProductionTree(source);
      for (double level : {-.125, -.03125, .03125, .125}) {
        const TrilinearCriticalValue value{TrilinearRational(level), 0, 0};
        unsigned crossings = 0;
        for (const auto &arc : tree.arcs)
          crossings += compareTrilinearCriticalValues(tree.nodes[arc.from].value, value) < 0 &&
                       compareTrilinearCriticalValues(value, tree.nodes[arc.to].value) < 0;
        const auto independent = trilinearLevelConnectivity(TrilinearField(source).cell({0, 0, 0}), level);
        require(crossings == independent.count,
                "Production face/body saddle tree disagrees with independent level connectivity");
      }
    }
    MedicalVolume fractional;
    fractional.dimensions = {3, 2, 2};
    fractional.density = {-.375f, .125f, .875f, .625f, -.625f, .25f,
                          .75f, -.25f, -.125f, .5f, -.875f, .375f};
    fractional.voxelToPatient[0][0] = -2;
    fractional.voxelToPatient[1][1] = 3;
    fractional.voxelToPatient[2][2] = 5;
    fractional.voxelToPatient[1][0] = 1;
    check(fractional, true);
    MedicalVolume chain; chain.dimensions = {4098, 2, 2};
    for (int z = 0; z < 2; ++z) for (int y = 0; y < 2; ++y) for (int x = 0; x < 4098; ++x)
      chain.density.push_back(float(x));
    TrilinearBuildOptions chainOptions;
    chainOptions.maxWorkingBytes = chainOptions.maxSweepBytes = 1024*1024;
    const auto longTree = trilinearProductionTree(chain, chainOptions);
    require(longTree.nodes.size() == 2 && longTree.arcs.size() == 1 &&
                trilinearProductionSample(longTree, {2048.5, .5, .5}).region.kind == ContourRegion::Kind::Arc,
            "Long monotone chains lost ownership or required unbudgeted path scratch");
    MedicalVolume tiled; tiled.dimensions = {18, 18, 18};
    unsigned state = 73019;
    for (unsigned i = 0; i < 18*18*18; ++i) {
      state = state*1664525u + 1013904223u;
      tiled.density.push_back((state >> 31) & 1);
    }
    TrilinearBuildOptions serialOptions, parallelOptions;
    serialOptions.kernelThreads = 1;
    parallelOptions.kernelThreads = 4;
    TrilinearKernelProfile profile;
    parallelOptions.kernelProfile = [&](auto p) {
      require(p.cells >= profile.cells && p.interiorCells >= profile.interiorCells,
              "Kernel profile counters went backwards");
      profile = p;
    };
    const auto serial = trilinearProductionTree(tiled, serialOptions);
    const auto parallel = trilinearProductionTree(tiled, parallelOptions);
    require(profile.cells == 17*17*17 && profile.interiorCells > 0 && profile.kernelWorkerSeconds > 0 &&
                profile.prepareWallSeconds > 0 && profile.coordinatorWallSeconds >= 0,
            "Kernel profile lost cells or phase timings");
    require(serial.nodes.size() == parallel.nodes.size() && serial.arcs.size() == parallel.arcs.size(),
            "Parallel local kernels changed the reduced tree size");
    for (unsigned i = 0; i < serial.nodes.size(); ++i)
      require(compareTrilinearCriticalValues(serial.nodes[i].value, parallel.nodes[i].value) == 0 &&
                  serial.nodes[i].anchor == parallel.nodes[i].anchor,
              "Parallel local kernels changed exact critical identities");
    for (unsigned i = 0; i < serial.arcs.size(); ++i)
      require(serial.arcs[i].from == parallel.arcs[i].from && serial.arcs[i].to == parallel.arcs[i].to,
              "Parallel local kernels changed contour incidence");
    for (unsigned i = 0; i < tiled.density.size(); ++i)
      require(serial.vertexRegions[i].kind == parallel.vertexRegions[i].kind &&
                  serial.vertexRegions[i].index == parallel.vertexRegions[i].index,
              "Parallel local kernels changed native ownership");
    unsigned checks = 0;
    parallelOptions.cancelled = [&] { return ++checks > 2; };
    bool parallelCancelled = false;
    try { trilinearProductionTree(tiled, parallelOptions); }
    catch (const TrilinearBuildCancelled &) { parallelCancelled = true; }
    require(parallelCancelled, "Parallel kernel batch ignored coordinator cancellation");
    TrilinearBuildOptions options;
    options.maxSweepBytes = 1;
    bool refused = false;
    try { trilinearProductionTree(constant, options); }
    catch (const std::length_error &) { refused = true; }
    require(refused, "Sweep budget was ignored");
    TrilinearBuildOptions workingLimit;
    workingLimit.maxWorkingBytes = 1;
    refused = false;
    try { trilinearProductionTree(constant, workingLimit); }
    catch (const std::length_error &) { refused = true; }
    require(refused, "Combined graph/sweep budget was ignored");
    options.maxSweepBytes = 1024*1024;
    bool cancel = false, cancelled = false;
    options.cancelled = [&] { return cancel; };
    options.progress = [&](auto p) { if (p.stage == TrilinearBuildStage::Join) cancel = true; };
    try { trilinearProductionTree(constant, options); }
    catch (const TrilinearBuildCancelled &) { cancelled = true; }
    require(cancelled, "Join/split sweep ignored cancellation");
    std::cout << "PASS implicit graph contour trees, plateau contraction, ownership and independent cut components\n";
  } catch (const std::exception &error) { std::cerr << "FAIL: " << error.what() << '\n'; return 1; }
}
