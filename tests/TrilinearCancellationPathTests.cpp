#include "topology/medical/TrilinearCancellationPaths.hpp"
#include "topology/medical/TrilinearExploration.hpp"
#include "topology/medical/TrilinearTubeRadius.hpp"
#include "topology/medical/TrilinearCancellationConstruction.hpp"
#include <iostream>

using namespace topology;
namespace {
void require(bool ok, const char *message) {
  if (!ok) throw std::runtime_error(message);
}
MedicalVolume peaks(int sign) {
  MedicalVolume v; v.dimensions = {7, 3, 3};
  v.voxelToPatient[0] = {2, 0, 0, 0};
  v.voxelToPatient[1] = {1, 3, 0, 0};
  const float heights[]{0, 8, 2, 6, 4, 5, 0};
  for (int z = 0; z < 3; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 7; ++x)
    v.density.push_back(sign*(heights[x] - 10*(std::abs(y - 1) + std::abs(z - 1))));
  return v;
}
// Tube radii test path safety with allowed(a) && allowed(b): valid because a
// child zone and its parent zone form one connected piece of the subdivided
// tree (arcs become vertices), so the tree path between two allowed regions
// never leaves them.
void zonesConnected() {
  for (unsigned seed = 1; seed < 6; ++seed) {
    MedicalVolume v; v.dimensions = {7, 6, 5};
    unsigned state = seed;
    for (int i = 0; i < 7*6*5; ++i) {
      state = state*1664525u + 1013904223u;
      v.density.push_back(float(int((state >> 8) % 41) - 20));
    }
    const auto tree = trilinearProductionTree(v);
    const TrilinearExploration exploration(tree, v);
    const auto &h = exploration.hierarchy;
    const unsigned n = tree.nodes.size();
    std::vector<std::vector<unsigned>> adjacent(n + tree.arcs.size());
    std::vector<unsigned> zone(adjacent.size());
    for (unsigned i = 0; i < n; ++i) zone[i] = h.nodeBranch[i];
    for (unsigned i = 0; i < tree.arcs.size(); ++i) {
      zone[n + i] = h.arcBranch[i];
      for (unsigned end : {tree.arcs[i].from, tree.arcs[i].to}) {
        adjacent[n + i].push_back(end); adjacent[end].push_back(n + i);
      }
    }
    for (unsigned child = 0; child < h.branches.size(); ++child) {
      const int parent = h.branches[child].parent;
      if (parent < 0) continue;
      const auto allowed = [&](unsigned u) { return zone[u] == child || zone[u] == unsigned(parent); };
      std::vector<unsigned> members;
      for (unsigned u = 0; u < zone.size(); ++u) if (allowed(u)) members.push_back(u);
      std::vector<bool> seen(zone.size());
      std::vector<unsigned> pending{members.front()};
      seen[members.front()] = true;
      std::size_t reached = 0;
      while (!pending.empty()) {
        const unsigned u = pending.back(); pending.pop_back(); ++reached;
        for (unsigned w : adjacent[u]) if (allowed(w) && !seen[w]) { seen[w] = true; pending.push_back(w); }
      }
      require(reached == members.size(), "A child zone and its parent zone are not connected");
    }
  }
}
void check(int sign) {
  const auto v = peaks(sign);
  const auto original = v.density;
  const auto tree = trilinearProductionTree(v);
  const TrilinearExploration exploration(tree, v);
  const auto &h = exploration.hierarchy;
  const auto branch = h.owner(trilinearProductionSample(tree, {5, 1, 1}).region);
  TrilinearPathOptions o; o.stepMm = .5;
  const auto paths = trilinearCancellationPaths(tree, h, branch, o);
  require(paths.saddle.kind == TrilinearLocationKind::NativeVertex &&
              paths.saddle.indexPosition == glm::dvec3(4, 1, 1), "Incorrect spatial saddle seed");
  for (const auto *path : {&paths.child, &paths.parent}) {
    require(path->points.size() >= 3 && path->stop == TrilinearPathStop::Stationary,
            "Constrained path failed to reach the fixture extremum");
    for (unsigned i = 1; i < path->points.size(); ++i) {
      const auto &a = path->points[i - 1], &b = path->points[i];
      require(sign*(b.originalHu - a.originalHu) > 0, "Path scalar keys are not strictly monotone");
      require(glm::length(b.positionMm - a.positionMm) <= o.stepMm*(1 + 1e-12),
              "Path discretization ignored physical step size");
      // Independent dense segment checks supplement the production Bernstein
      // certificate and ensure ORIGINAL continuous ownership, not nearest voxel.
      double previous = a.originalHu;
      for (unsigned j = 1; j <= 16; ++j) {
        const auto p = glm::mix(a.indexPosition, b.indexPosition, j/16.);
        const auto s = trilinearProductionSample(tree, p);
        const double value = s.value.convert_to<double>();
        require(sign*(value - previous) > 0 && h.owner(s.region) == path->zone,
                "A monotone path crossed a foreign continuous topological zone");
        previous = value;
      }
    }
  }
  require(glm::length(paths.child.points.back().indexPosition - glm::dvec3(5, 1, 1)) < 1e-6 &&
              glm::length(paths.parent.points.back().indexPosition - glm::dvec3(3, 1, 1)) < 1e-6,
          "Child and parent paths did not diverge toward their distinct extrema");
  TrilinearRadiusOptions radiusOptions;
  radiusOptions.maximumMm = 1;
  radiusOptions.toleranceMm = .025;
  radiusOptions.subdivisionDepth = 6;
  const auto radii = trilinearTubeRadii(tree, h, paths, radiusOptions);
  require(!radii.budgetExceeded && radii.baseMm > 0 &&
              radii.childMm.size() == paths.child.points.size() &&
              radii.parentMm.size() == paths.parent.points.size(),
          "Obstacle-aware radii were not constructed within the reference budget");
  for (const auto &pair : {std::make_pair(&paths.child, &radii.childMm),
                            std::make_pair(&paths.parent, &radii.parentMm)}) {
    require(pair.second->back() == 0, "Tube radius did not shrink to zero at the tip");
    for (unsigned i = 0; i < pair.second->size(); ++i) {
      require((*pair.second)[i] <= radii.baseMm, "Tube exceeded saddle base radius");
      // Independent sphere membership oracle: sample rings inside every ball.
      const auto inverse = glm::inverse(glm::dmat3(v.voxelToPatient));
      for (int z = -2; z <= 2; ++z) for (int y = -2; y <= 2; ++y) for (int x = -2; x <= 2; ++x) {
        const glm::dvec3 direction(x, y, z);
        if (glm::length(direction) > 2) continue;
        const auto p = pair.first->points[i].indexPosition + inverse*(direction*((*pair.second)[i]/2));
        if (!TrilinearField(v).sample(p)) continue;
        const auto owner = h.owner(trilinearProductionSample(tree, p).region);
        require(owner == paths.child.zone || owner == paths.parent.zone,
                "Tabulated tube ball intersects a foreign ORIGINAL continuous zone");
      }
    }
  }
  radiusOptions.maxQueries = 1;
  require(trilinearTubeRadii(tree, h, paths, radiusOptions).budgetExceeded,
          "Radius exhaustion was hidden as completed geometric construction");
  radiusOptions.maxQueries = 200000;
  const auto generated = trilinearConstructCancellation(tree, h, branch, o, radiusOptions);
  if (!generated.operation || generated.flattening) std::cerr << generated.reason << '\n';
  require(generated.operation && !generated.flattening && generated.operation->tubes.size() == 2,
          "Automatic paths/radii did not generate a genuine pair of tube tables");
  TrilinearCancellation state(h);
  state.append(*generated.operation);
  // Independent 3D threshold components, using dense 6-neighbor flood filling,
  // not the constructor's hierarchy/radius checks. HU remains unchanged.
  const glm::ivec3 grid(49, 17, 17);
  std::vector<double> before, after;
  for (int z = 0; z < grid.z; ++z) for (int y = 0; y < grid.y; ++y) for (int x = 0; x < grid.x; ++x) {
    const auto p = glm::dvec3(x, y, z)/8.;
    const auto sample = trilinearProductionSample(tree, p);
    const auto owner = h.owner(sample.region);
    const double hu = sample.value.convert_to<double>();
    const auto patient = glm::dvec3(glm::dmat4(v.voxelToPatient)*glm::dvec4(p, 1));
    before.push_back(sign*hu);
    after.push_back(sign*state.sample(owner, patient, hu).value);
  }
  const auto components = [&](const auto &values, double level) {
    std::vector<bool> seen(values.size());
    unsigned count = 0;
    for (unsigned seed = 0; seed < values.size(); ++seed) {
      if (seen[seed] || values[seed] <= level) continue;
      ++count; std::vector<unsigned> pending{seed}; seen[seed] = true;
      while (!pending.empty()) {
        const auto id = pending.back(); pending.pop_back();
        const glm::ivec3 p(id % grid.x, (id / grid.x) % grid.y, id / (grid.x*grid.y));
        for (int axis = 0; axis < 3; ++axis) for (int s : {-1, 1}) {
          auto q = p; q[axis] += s;
          if (q[axis] < 0 || q[axis] >= grid[axis]) continue;
          const auto next = (q.z*grid.y + q.y)*grid.x + q.x;
          if (!seen[next] && values[next] > level) { seen[next] = true; pending.push_back(next); }
        }
      }
    }
    return count;
  };
  for (double level : {4.125, 4.5, 4.875})
    require(components(before, level) == 3 && components(after, level) == 2,
            "Generated 3D tube field did not remove the intended super/sublevel component");
  for (double level = .125; level < 8; level += .25) {
    const auto initial = components(before, level);
    require(components(after, level) == initial - unsigned(level > 4 && level < 5),
            "Generated 3D simplification sweep created an unexpected threshold component");
  }
  const auto extrema = [&](const auto &values, bool maximum) {
    unsigned count = 0;
    for (int z = 1; z + 1 < grid.z; ++z) for (int y = 1; y + 1 < grid.y; ++y)
      for (int x = 1; x + 1 < grid.x; ++x) {
        const int id = (z*grid.y + y)*grid.x + x;
        bool strict = true;
        for (int offset : {-1, 1, -grid.x, grid.x, -grid.x*grid.y, grid.x*grid.y})
          strict &= maximum ? values[id] > values[id + offset] : values[id] < values[id + offset];
        count += strict;
      }
    return count;
  };
  require(extrema(before, true) == 3 && extrema(after, true) == 2 &&
              extrema(before, false) == 0 && extrema(after, false) == 0,
          "Generated cancellation created a new strict interior grid extremum");
  require(state.undo(), "Generated operation cannot be canonically undone");
  o.maxQueries = 1;
  const auto limited = trilinearCancellationPaths(tree, h, branch, o);
  require(limited.queries == 1 && (limited.child.stop == TrilinearPathStop::Budget ||
              limited.parent.stop == TrilinearPathStop::Budget), "Path query budget was hidden as an extremum");
  o.build.cancelled = [] { return true; };
  bool cancelled = false;
  try { trilinearCancellationPaths(tree, h, branch, o); }
  catch (const TrilinearBuildCancelled &) { cancelled = true; }
  require(cancelled && v.density == original, "Trace ignored cancellation or changed CT");
}
void nonNative() {
  unsigned traced = 0;
  for (int sign : {-1, 1}) {
    MedicalVolume v; v.dimensions = {2, 2, 2};
    for (int z = 0; z < 2; ++z) for (int y = 0; y < 2; ++y) for (int x = 0; x < 2; ++x)
      v.density.push_back(sign*(x*y + x*z + y*z - x - y - z));
    const auto tree = trilinearProductionTree(v);
    const TrilinearExploration exploration(tree, v);
    for (unsigned i = 0; i < exploration.hierarchy.branches.size(); ++i) {
      if (exploration.hierarchy.branches[i].parent < 0) continue;
      const auto paths = trilinearCancellationPaths(tree, exploration.hierarchy, i);
      if (paths.saddle.kind != TrilinearLocationKind::BodySaddle) continue;
      require(paths.child.points.size() > 2 && paths.parent.points.size() > 2,
              "Isolated body saddle failed to launch both constrained paths");
      ++traced;
    }
  }
  require(traced > 0, "Non-native body saddle path fixture was not exercised");
}
void insufficientParent() {
  for (int sign : {-1, 1}) {
    MedicalVolume v; v.dimensions = {11, 3, 3};
    const float peaks[]{0, 8, 2, 6, 4, 5, 5, 5, 5, 5, 0};
    for (int z = 0; z < 3; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 11; ++x)
      v.density.push_back(sign*(peaks[x] - 10*(std::abs(y - 1) + std::abs(z - 1))));
    const auto tree = trilinearProductionTree(v);
    const TrilinearExploration exploration(tree, v, 1000000, {},
        TrilinearBranchCriterion::SampleSupportVolume);
    const auto &h = exploration.hierarchy;
    const auto branch = h.owner(trilinearProductionSample(tree, {3, 1, 1}).region);
    TrilinearPathOptions po; po.stepMm = .125;
    TrilinearRadiusOptions ro; ro.maximumMm = .5; ro.subdivisionDepth = 6; ro.toleranceMm = .01;
    const auto generated = trilinearConstructCancellation(tree, h, branch, po, ro);
    if (!generated.operation) std::cerr << generated.reason << '\n';
    require(generated.operation && !generated.flattening &&
                generated.operation->transform.scale > 0 && generated.operation->transform.scale < 1,
            "Insufficient parent height did not generate saddle-centered child scaling");
    require(std::abs(generated.operation->transform.apply(sign*4) - sign*4) < 1e-12,
            "Automatic child scaling shifted the original attachment saddle");
    TrilinearCancellation state(h); state.append(*generated.operation);
    require(sign*state.sample(branch, {3, 1, 1}, sign*6).value < 5 &&
                state.undo() && state.sample(branch, {3, 1, 1}, sign*6).value == sign*6,
            "Generated scaling did not fit the child below its parent or canonically restore it");
  }
}
} // namespace
int main() {
  try {
    zonesConnected();
    check(-1); check(1);
    nonNative();
    insufficientParent();
    std::cout << "PASS automatic maximum/minimum paths, patient-space shear, continuous zones and budgets\n";
  } catch (const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
}
