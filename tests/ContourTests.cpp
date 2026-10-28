#include "topology/medical/VolumeTopology.hpp"
#include "topology/medical/ContourBranches.hpp"
#include <algorithm>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
OrganVolume grid(glm::ivec3 dims) {
  OrganVolume v;
  v.dimensions = dims;
  const unsigned size = dims.x * dims.y * dims.z;
  v.density.assign(size, 0);
  v.mask.assign(size, 1);
  v.sourceIds.resize(size);
  std::iota(v.sourceIds.begin(), v.sourceIds.end(), 0);
  v.count = size;
  v.setField(ScalarField::Hounsfield);
  return v;
}
Graph check(OrganVolume &v, ScalarField field) {
  v.count = std::count(v.mask.begin(), v.mask.end(), 1);
  v.setField(field);
  const auto segmentation = volumeContourSegmentation(v, field);
  const auto &graph = segmentation.graph;
  require(graph.cycleRank() == 0, "Contour output contains cycles");
  require(segmentation.field == field &&
              segmentation.voxelRegions.size() == v.mask.size() &&
              segmentation.nodeVoxels.size() == graph.nodes.size() &&
              segmentation.arcVoxels.size() == graph.edges.size(),
          "Contour partition metadata does not match the field/graph");
  std::vector<unsigned> ownership(v.mask.size());
  const auto verify = [&](const auto &regions, ContourRegion::Kind kind) {
    for (unsigned r = 0; r < regions.size(); ++r)
      for (unsigned id : regions[r]) {
        require(id < v.mask.size() && v.mask[id], "Partition escaped organ");
        const auto owner = segmentation.voxelRegions[id];
        require(owner.kind == kind && owner.index == r,
                "Region lists and voxel lookup disagree");
        ++ownership[id];
        if (kind == ContourRegion::Kind::Node)
          require(v.scalar[id] == graph.nodes[r].position.y,
                  "Critical plateau assigned to a different scalar value");
        else {
          const auto &edge = graph.edges[r];
          require(graph.nodes[edge.from].position.y < v.scalar[id] &&
                      v.scalar[id] < graph.nodes[edge.to].position.y,
                  "Open arc owns a critical or out-of-range voxel");
        }
      }
  };
  verify(segmentation.nodeVoxels, ContourRegion::Kind::Node);
  verify(segmentation.arcVoxels, ContourRegion::Kind::Arc);
  for (unsigned i = 0; i < v.mask.size(); ++i) {
    require(
        ownership[i] == (v.mask[i] ? 1u : 0u),
        "Contour center ownership must be an exhaustive disjoint partition");
    require((segmentation.voxelRegions[i].kind ==
             ContourRegion::Kind::Outside) == !v.mask[i],
            "Background must not have contour ownership");
  }
  std::vector<bool> covered(v.mask.size(), false);
  for (const auto &node : graph.nodes)
    for (unsigned id : node.members) {
      require(id < v.mask.size() && v.mask[id],
              "Contour ROI escaped original organ");
      covered[id] = true;
    }
  for (unsigned i = 0; i < v.mask.size(); ++i)
    if (v.mask[i])
      require(covered[i], "Contour ROI lost a source voxel");
  return graph;
}

// Independent reference: intersect every explicit tetrahedron, then count the
// connected intersection polygons by shared mesh edges at each regular level.
void checkLevelSets(OrganVolume &v) {
  const auto graph = check(v, ScalarField::Hounsfield);
  const auto continuous =
      volumeContourSegmentation(v, ScalarField::Hounsfield, true);
  for (unsigned i = 0; i < v.mask.size(); ++i) {
    const auto center = continuous.sample(glm::vec3(v.coordinates(i)));
    require(center.value == v.scalar[i] &&
                center.region.kind == continuous.voxelRegions[i].kind &&
                center.region.index == continuous.voxelRegions[i].index,
            "Continuous lookup disagrees with native center ownership");
  }
  const glm::ivec3 dims = v.dimensions + 1;
  const unsigned cornerCount = dims.x * dims.y * dims.z;
  const auto index = [&](glm::ivec3 p) {
    return static_cast<unsigned>((p.z * dims.y + p.y) * dims.x + p.x);
  };
  std::vector<float> values(cornerCount + v.mask.size());
  for (int z = 0; z < dims.z; ++z)
    for (int y = 0; y < dims.y; ++y)
      for (int x = 0; x < dims.x; ++x) {
        double sum = 0;
        unsigned count = 0;
        for (int c = z - 1; c <= z; ++c)
          for (int b = y - 1; b <= y; ++b)
            for (int a = x - 1; a <= x; ++a)
              if (a >= 0 && b >= 0 && c >= 0 && a < v.dimensions.x &&
                  b < v.dimensions.y && c < v.dimensions.z) {
                sum += v.scalar[v.index({a, b, c})];
                ++count;
              }
        values[index({x, y, z})] = static_cast<float>(sum / count);
      }
  std::vector<std::array<unsigned, 4>> tetrahedra;
  for (unsigned i = 0; i < v.mask.size(); ++i) {
    values[cornerCount + i] = v.scalar[i];
    const auto p = v.coordinates(i);
    for (int a = 0; a < 3; ++a)
      for (int side = 0; side <= 1; ++side) {
        auto q = p;
        q[a] += side;
        auto b = q, c = q;
        ++b[(a + 1) % 3];
        ++c[(a + 2) % 3];
        auto d = b;
        ++d[(a + 2) % 3];
        tetrahedra.push_back({cornerCount + i, index(q), index(b), index(d)});
        tetrahedra.push_back({cornerCount + i, index(q), index(d), index(c)});
      }
  }
  auto levels = values;
  std::sort(levels.begin(), levels.end());
  levels.erase(std::unique(levels.begin(), levels.end()), levels.end());
  for (size_t k = 1; k < levels.size(); ++k) {
    const float level = (levels[k - 1] + levels[k]) * 0.5f;
    std::map<std::pair<unsigned, unsigned>, unsigned> intersections;
    std::vector<unsigned> parent;
    const auto root = [&](unsigned u) {
      while (parent[u] != u)
        u = parent[u];
      return u;
    };
    for (const auto &tet : tetrahedra) {
      std::vector<unsigned> polygon;
      for (unsigned a = 0; a < 4; ++a)
        for (unsigned b = a + 1; b < 4; ++b)
          if ((values[tet[a]] < level) != (values[tet[b]] < level)) {
            const auto key = std::minmax(tet[a], tet[b]);
            const unsigned next = parent.size();
            const auto result = intersections.emplace(key, next);
            if (result.second)
              parent.push_back(next);
            polygon.push_back(result.first->second);
          }
      for (unsigned i = 1; i < polygon.size(); ++i)
        parent[root(polygon[i])] = root(polygon[0]);
    }
    unsigned components = 0;
    for (unsigned i = 0; i < parent.size(); ++i)
      components += root(i) == i;
    unsigned arcs = 0;
    for (const auto &edge : graph.edges) {
      const float low = graph.nodes[edge.from].position.y,
                  high = graph.nodes[edge.to].position.y;
      arcs += low < level && level < high;
    }
    require(arcs == components,
            "Contour arcs disagree with independent tetrahedral level sets");
  }
  // Barycentric interior samples in every explicit tetrahedron use an
  // independently assembled field, including cells crossing critical values.
  const auto position = [&](unsigned id) {
    if (id >= cornerCount)
      return glm::vec3(v.coordinates(id - cornerCount));
    return glm::vec3(id % dims.x, (id / dims.x) % dims.y,
                     id / (dims.x * dims.y)) -
           0.5f;
  };
  for (const auto &tet : tetrahedra) {
    const auto p = (position(tet[0]) + position(tet[1]) + position(tet[2]) +
                    position(tet[3])) *
                   0.25f;
    const float expected =
        (values[tet[0]] + values[tet[1]] + values[tet[2]] + values[tet[3]]) *
        0.25f;
    const auto sampled = continuous.sample(p);
    const ContourBranches branches(continuous.graph);
    const auto interpolated = continuous.interpolate(p);
    require(
        branches.locate(
            branches.owner(continuous.vertexRegions[interpolated.low]),
            branches.owner(continuous.vertexRegions[interpolated.high]),
            interpolated.value,
            continuous.graph) == branches.owner(sampled.region),
        "Branch parent walk disagrees with independent contour path reference");
    require(
        std::abs(sampled.value - expected) < 1e-5f,
        "Continuous sample differs from independent barycentric interpolation");
    require(sampled.region.kind != ContourRegion::Kind::Outside,
            "Interior tetrahedron sample has no contour region");
  }
}
} // namespace
int main(int argc, char **argv) {
  try {
    auto cube = grid({3, 3, 3});
    auto constant = check(cube, ScalarField::Hounsfield);
    require(constant.nodes.size() == 1 &&
                constant.nodes[0].members.size() == 27,
            "Constant plateau should collapse to one contour node");
    auto height = check(cube, ScalarField::SuperiorHeight);
    bool missingDataRejected = false;
    try {
      volumeContourSegmentation(cube, ScalarField::SuperiorHeight)
          .sample({0, 0, 0});
    } catch (const std::logic_error &) {
      missingDataRejected = true;
    }
    require(missingDataRejected,
            "Continuous query without retained data must fail explicitly");
    const auto continuousHeight =
        volumeContourSegmentation(cube, ScalarField::SuperiorHeight, true);
    for (float z : {-0.5f, -0.25f, 0.f, 0.5f, 1.25f, 2.5f}) {
      const auto sample = continuousHeight.sample({0.5f, 1.f, z});
      require(std::abs(sample.value - z) < 1e-6f &&
                  sample.region.kind != ContourRegion::Kind::Outside,
              "Continuous height must reproduce affine field at boundaries and "
              "interiors");
    }
    require(continuousHeight.sample({-0.51f, 0, 0}).region.kind ==
                ContourRegion::Kind::Outside,
            "Outside sample classified inside domain");
    require(height.nodes.size() == 2 && height.edges.size() == 1,
            "Linear height on a cube must have one contour arc");
    require(height.nodes.front().position.y != height.nodes.back().position.y,
            "Lost physical height range");
    // Connected lower slab with two separated upper columns: a genuine split.
    auto fork = grid({5, 2, 4});
    for (unsigned i = 0; i < fork.mask.size(); ++i) {
      const auto p = fork.coordinates(i);
      fork.mask[i] = p.z == 0 || p.x == 0 || p.x == 4;
    }
    auto branched = check(fork, ScalarField::SuperiorHeight);
    require(branched.componentCount() == 1 && branched.nodes.size() == 4 &&
                branched.edges.size() == 3,
            "Height contour tree should split into two upper leaves");
    const auto beforeMask = fork.mask;
    const auto beforeDensity = fork.density;
    const auto beforeScalar = fork.scalar;
    const auto beforeSourceIds = fork.sourceIds;
    const auto partition =
        volumeContourSegmentation(fork, ScalarField::SuperiorHeight);
    const auto repeated =
        volumeContourSegmentation(fork, ScalarField::SuperiorHeight);
    const auto left = partition.voxelRegions[fork.index({0, 0, 2})];
    const auto right = partition.voxelRegions[fork.index({4, 0, 2})];
    require(left.kind == ContourRegion::Kind::Arc &&
                right.kind == ContourRegion::Kind::Arc &&
                left.index != right.index,
            "Disconnected contours at the same scalar must have distinct "
            "ownership");
    const auto continuousFork =
        volumeContourSegmentation(fork, ScalarField::SuperiorHeight, true);
    const auto leftSample = continuousFork.sample({0.2f, 0.2f, 2.2f});
    const auto rightSample = continuousFork.sample({3.8f, 0.2f, 2.2f});
    require(leftSample.region.kind == ContourRegion::Kind::Arc &&
                rightSample.region.kind == ContourRegion::Kind::Arc &&
                leftSample.region.index != rightSample.region.index,
            "Continuous same-valued disconnected contours were merged");
    require(continuousFork.sample({2.f, 0.2f, 2.2f}).region.kind ==
                ContourRegion::Kind::Outside,
            "Continuous lookup filled a masked-out cube");
    require(partition.arcVoxels == repeated.arcVoxels &&
                partition.nodeVoxels == repeated.nodeVoxels,
            "Contour ownership must be deterministic for identical input");
    for (unsigned i = 0; i < fork.mask.size(); ++i)
      require(partition.voxelRegions[i].kind == repeated.voxelRegions[i].kind &&
                  partition.voxelRegions[i].index ==
                      repeated.voxelRegions[i].index,
              "Repeated contour lookup changed IDs");
    const auto legacy = volumeContourTree(fork, ScalarField::SuperiorHeight);
    require(legacy.nodes.size() == partition.graph.nodes.size() &&
                legacy.edges.size() == partition.graph.edges.size(),
            "Legacy contour API changed graph structure");
    bool overlappingSelection = false;
    std::vector<unsigned> selectionCount(fork.mask.size());
    for (unsigned i = 0; i < legacy.nodes.size(); ++i) {
      require(legacy.nodes[i].members == partition.graph.nodes[i].members,
              "Legacy selection ROI changed");
      for (unsigned id : legacy.nodes[i].members)
        overlappingSelection |= ++selectionCount[id] > 1;
    }
    require(overlappingSelection,
            "Fixture must distinguish selection ROIs from ownership");
    require(fork.mask == beforeMask && fork.density == beforeDensity &&
                fork.scalar == beforeScalar &&
                fork.sourceIds == beforeSourceIds,
            "Contour ownership modified native data or provenance");
    // Closed cube unions use geometric contacts, not the six-neighbor center
    // graph.
    auto islands = grid({5, 1, 1});
    islands.mask = {1, 1, 0, 1, 1};
    require(check(islands, ScalarField::Hounsfield).componentCount() == 2,
            "Disconnected contour domains must stay a forest");
    auto ring = grid({3, 3, 1});
    ring.mask[ring.index({1, 1, 0})] = 0;
    bool rejected = false;
    try {
      check(ring, ScalarField::SuperiorHeight);
    } catch (const std::runtime_error &e) {
      rejected = std::string(e.what()).find("independent tunnels") !=
                 std::string::npos;
    }
    require(rejected, "A tunnel was silently cut into a contour tree");
    auto shell = grid({3, 3, 3});
    shell.mask[shell.index({1, 1, 1})] = 0;
    require(check(shell, ScalarField::SuperiorHeight).componentCount() == 1,
            "A cavity is not a tunnel");
    // Exercise HU plateaus and deterministic tie removal on contractible
    // domains.
    for (unsigned code = 0; code < 81; ++code) {
      auto v = grid({2, 2, 1});
      unsigned digits = code;
      for (float &x : v.density) {
        x = digits % 3;
        digits /= 3;
      }
      checkLevelSets(v);
    }
    for (unsigned seed = 1; seed <= 12; ++seed) {
      auto v = grid({2, 2, 2});
      unsigned state = seed;
      for (float &value : v.density) {
        state = state * 1664525u + 1013904223u;
        value = (state >> 16) % 7;
      }
      checkLevelSets(v);
    }
    for (unsigned mask = 1; mask < 256; ++mask) {
      auto v = grid({2, 2, 2});
      for (unsigned i = 0; i < v.mask.size(); ++i) {
        v.mask[i] = (mask >> i) & 1;
        v.density[i] = (i * 7 + mask) % 5;
      }
      check(v, ScalarField::Hounsfield);
    }
    if (argc > 1) {
      const auto source = loadMedicalVolume(argv[1]);
      const int label = argc > 2 ? std::stoi(argv[2]) : 2;
      auto organ = cropOrgan(source, label, ScalarField::SuperiorHeight);
      for (auto field :
           {ScalarField::SuperiorHeight, ScalarField::Hounsfield}) {
        try {
          const auto graph = check(organ, field);
          std::cout << organName(label) << " field " << static_cast<int>(field)
                    << ": " << graph.nodes.size() << " contour nodes, "
                    << graph.edges.size() << " arcs\n";
        } catch (const std::runtime_error &e) {
          if (std::string(e.what()).find("independent tunnels") ==
              std::string::npos)
            throw;
          std::cout << "Domain correctly rejected: " << e.what() << '\n';
        }
      }
    }
    std::cout << "PASS contour PL cubes, split saddle, plateaus, source ROI, "
                 "components and tunnel guard\n";
  } catch (const std::exception &e) {
    std::cerr << "FAIL: " << e.what() << '\n';
    return 1;
  }
}
