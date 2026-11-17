#include "topology/medical/TrilinearNodeLocation.hpp"
#include "topology/medical/TrilinearCriticalPoints.hpp"
#include "../src/medical/TrilinearImplicitGraph.hpp"
#include <iostream>
#include <numeric>

using namespace topology;
namespace {
void require(bool ok, const char *message) {
  if (!ok) throw std::runtime_error(message);
}
template<class F> MedicalVolume volume(glm::ivec3 d, F f) {
  MedicalVolume v; v.dimensions = d;
  for (int z = 0; z < d.z; ++z) for (int y = 0; y < d.y; ++y) for (int x = 0; x < d.x; ++x)
    v.density.push_back(float(f(glm::dvec3(x, y, z))));
  return v;
}
void check(const MedicalVolume &v, bool body) {
  const auto original = v.density;
  // Exercise every extra event, including widgets suppressed by tree reduction.
  const auto graph = detail::trilinearImplicitGraph(v);
  TrilinearContourTree all; all.nativeSource = &v;
  for (unsigned id = 0; id < graph.size(); ++id)
    all.nodes.push_back({graph.value(id), 0, id});
  std::vector<unsigned> requests(all.nodes.size());
  std::iota(requests.begin(), requests.end(), 0);
  const auto locations = trilinearNodeLocations(all, requests);
  unsigned faces = 0, bodies = 0;
  for (unsigned i = 0; i < locations.size(); ++i) {
    const auto &l = locations[i];
    if (l.kind == TrilinearLocationKind::Unresolved) {
      require(!l.reason.empty(), "Unresolved event must have an observable reason");
      continue;
    }
    const auto scalar = *TrilinearField(v).sample(l.indexPosition);
    const auto &e = all.nodes[i].value;
    const double expected = e.a.convert_to<double>() + e.b.convert_to<double>()*std::sqrt(e.d.convert_to<double>());
    require(std::abs(scalar - expected) < 1e-9, "Physical event location has incorrect original HU");
    if (l.kind == TrilinearLocationKind::FaceSaddle) ++faces;
    if (l.kind == TrilinearLocationKind::BodySaddle) {
      ++bodies;
      require(glm::length(l.indexPosition - glm::dvec3(.5)) < 1e-12,
              "Body anchor was mistaken for a native linear index");
    }
  }
  require(body ? bodies == 1 : faces > 0, "Missing isolated physical event correspondence");
  const auto production = trilinearProductionTree(v);
  requests.resize(production.nodes.size());
  std::iota(requests.begin(), requests.end(), 0);
  const auto a = trilinearNodeLocations(production, requests);
  TrilinearBuildOptions parallel; parallel.kernelThreads = 2;
  const auto b = trilinearNodeLocations(production, requests, parallel);
  for (unsigned i = 0; i < a.size(); ++i)
    require(a[i].kind == b[i].kind && a[i].indexPosition == b[i].indexPosition,
            "Worker scheduling changed physical event correspondence");
  require(v.density == original, "Localization changed original CT");
}
} // namespace
int main() {
  try {
    check(volume({2, 2, 2}, [](auto p) {
      return p.x*p.y + p.x*p.z + p.y*p.z - p.x - p.y - p.z;
    }), true);
    for (int axis = 0; axis < 3; ++axis)
      check(volume({3, 3, 3}, [=](auto p) {
        return 8*(p[(axis + 1) % 3] - .25)*(p[(axis + 2) % 3] - .75) + 3*p[axis];
      }), false);
    auto v = volume({2, 2, 2}, [](auto p) { return (p.x - .5)*(p.y - .5)*(p.z - .5); });
    const auto g = detail::trilinearImplicitGraph(v);
    TrilinearContourTree tree; tree.nativeSource = &v;
    for (unsigned i = g.nativeCount(); i < g.size(); ++i) tree.nodes.push_back({g.value(i), 0, i});
    std::vector<unsigned> ids(tree.nodes.size()); std::iota(ids.begin(), ids.end(), 0);
    for (const auto &l : trilinearNodeLocations(tree, ids))
      require(l.kind != TrilinearLocationKind::BodySaddle,
              "Degenerate stationary lines became an invented isolated body saddle");
    tree.nodes.push_back({{0, 0, 0}, 0, g.size() + 7});
    require(trilinearNodeLocations(tree, {unsigned(tree.nodes.size() - 1)})[0].kind ==
                TrilinearLocationKind::Unresolved, "Unknown anchor must not decode to a voxel");
    TrilinearBuildOptions cancelled; cancelled.cancelled = [] { return true; };
    bool stopped = false;
    try { trilinearNodeLocations(tree, {0}, cancelled); }
    catch (const TrilinearBuildCancelled &) { stopped = true; }
    require(stopped, "Physical replay ignored cancellation");
    bool rejected = false;
    tree.nativeSource = nullptr;
    try { trilinearNodeLocations(tree, {}); }
    catch (const std::invalid_argument &) { rejected = true; }
    require(rejected, "Reference anchors were interpreted as production coordinates");
    std::cout << "PASS physical native/face/body provenance, deterministic replay and explicit degeneracy\n";
  } catch (const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
}
