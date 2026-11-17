#include "topology/medical/TrilinearCancellation.hpp"
#include "topology/medical/TrilinearRay.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition) throw std::runtime_error(message);
}
void near(double actual, double expected, const char *message) {
  require(std::abs(actual - expected) <= 1e-12*std::max(1., std::abs(expected)), message);
}
template<class F> void rejects(F f) {
  bool rejected = false;
  try { f(); } catch (const std::invalid_argument &) { rejected = true; }
  require(rejected, "Invalid cancellation input was accepted");
}
ContourBranches hierarchy() {
  ContourBranches h(Graph{});
  h.branches.resize(4);
  h.branches[0].parent = 1;
  h.branches[1].parent = 3;
  h.branches[2].parent = 3;
  return h;
}
TrilinearCancellationTube tube(unsigned zone) {
  // At v=4, interpolation is 1/4 between these scalar keys, not 1/2.
  return {zone, 2, {{2, {0, 0, 0}, 2, 10}, {10, {8, 0, 0}, 2, 2}}};
}
void tableAndBlend() {
  const auto h = hierarchy();
  TrilinearCancellation state(h);
  state.append({0, {}, {tube(0)}});
  const auto center = state.sample(0, {2, 0, 0}, 4);
  near(center.value, 8, "Tube lookup was not indexed by scalar");
  require(center.blend == 1 && center.tube == 0, "Tube axis must use full replacement");
  near(state.sample(0, {2, 1.5, 0}, 4).value, 6, "Weber annular blend is incorrect");
  near(state.sample(0, {2, 1, 0}, 4).value, 8, "Sigma > 1 must create a full-width interior");
  near(state.sample(0, {2, 2, 0}, 4).value, 4, "Boundary must retain original scalar");
  near(state.sample(0, {2, 3, 0}, 4).value, 4, "Outside tube changed the field");
  near(state.sample(2, {2, 0, 0}, 4).value, 4, "Tube leaked into a different topological zone");
  near(state.sample(0, {0, 0, 0}, -3).value, 10, "Low endpoint clamping is not explicit");
  near(state.sample(0, {8, 0, 0}, 30).value, 2, "High endpoint clamping is not explicit");
  const auto before = state.sample(0, {2, 1.5, 0}, 4).value;
  auto bad = tube(1); bad.sigma = 1;
  rejects([&] { state.append({1, {}, {bad}}); });
  require(state.operations().size() == 1 && state.sample(0, {2, 1.5, 0}, 4).value == before,
          "Failed operation corrupted canonical state");
  require(state.undo() && !state.undo(), "Undo/empty undo semantics failed");
  auto zero = tube(0);
  for (auto &p : zero.points) p.radiusMm = 0;
  state.append({0, {}, {zero}});
  require(state.sample(0, {2, 0, 0}, 4).value == 4 &&
              state.sample(0, {2, 0, 0}, 4).tube == -1,
          "Zero-radius tube divided by zero or altered the field");
}
void compositionAndUndo() {
  const auto h = hierarchy();
  TrilinearCancellation state(h);
  state.append({0, {.5, 1}, {tube(0)}});
  // Original 6 -> scaled 4 -> table ft(4)=8.
  near(state.sample(0, {2, 0, 0}, 6).value, 8, "Scale must precede tube lookup/blend");
  state.append({1, {.25, -2}, {}});
  near(state.transforms()[0].scale, .125, "Nested scales were added instead of multiplied");
  near(state.transforms()[0].bias, -1.75, "Nested bias composition order is wrong");
  near(state.sample(0, {2, 0, 0}, 6).value, 0,
       "Ancestor scaling did not transform old tube replacement values");
  near(state.sample(0, {2, 3, 0}, 6).value, -1,
       "Ancestor scaling did not transform original child scalar");
  near(state.sample(1, {0, 0, 0}, 6).value, -.5, "Ancestor zone transform failed");
  near(state.sample(2, {0, 0, 0}, 6).value, 6, "Nested operation changed sibling zone");
  require(state.undo(), "Nested undo failed");
  near(state.sample(0, {2, 0, 0}, 6).value, 8, "Undo changed prior tube tables");
  for (unsigned i = 0; i < 100; ++i) {
    // Noninvertible flattening followed by canonical restoration.
    state.append({1, {0, 7}, {}});
    require(state.tubes().empty() && state.sample(0, {2, 0, 0}, 6).value == 7,
            "Flattening must remove collapsed tube keys");
    require(state.undo() && state.sample(0, {2, 0, 0}, 6).value == 8,
            "Canonical undo accumulated inverse-transform drift");
  }
}
void strongestTube() {
  const auto h = hierarchy();
  TrilinearCancellation state(h);
  auto a = tube(1), b = tube(1);
  for (auto &p : a.points) { p.positionMm = {0, 0, 0}; p.replacement = 20; }
  for (auto &p : b.points) { p.positionMm = {1, 0, 0}; p.replacement = 40; }
  state.append({0, {}, {a}});
  state.append({1, {}, {b}});
  auto s = state.sample(1, {2.5, 0, 0}, 4);
  near(s.value, 22, "Most-influential tube must win, not accumulate");
  require(s.tube == 1 && s.blend == .5, "Influence selection used Euclidean distance alone");
  s = state.sample(1, {.5, 0, 0}, 4);
  require(s.tube == 0 && s.value == 20, "Saturated ties must be canonical");
}
void invalidInputs() {
  auto h = hierarchy();
  TrilinearCancellation state(h);
  rejects([&] { state.append({3, {}, {}}); });
  rejects([&] { state.append({4, {}, {}}); });
  rejects([&] { state.append({0, {-1, 0}, {}}); });
  rejects([&] { state.append({0, {1, std::numeric_limits<double>::infinity()}, {}}); });
  auto bad = tube(0);
  bad.points[1].value = bad.points[0].value;
  rejects([&] { state.append({0, {}, {bad}}); });
  bad = tube(0); bad.points[0].radiusMm = -1;
  rejects([&] { state.append({0, {}, {bad}}); });
  bad = tube(2);
  rejects([&] { state.append({0, {}, {bad}}); });
  bad = tube(0);
  rejects([&] { state.append({0, {}, {bad, bad}}); });
  state.append({1, {}, {}});
  rejects([&] { state.append({0, {}, {}}); });
  rejects([&] { state.append({1, {}, {}}); });
  rejects([&] { state.sample(0, {0, 0, 0}, std::numeric_limits<double>::quiet_NaN()); });
  h.branches[3].parent = 0;
  rejects([&] { TrilinearCancellation cycle(h); });
}
void analyticReversal() {
  // Independent 1D section of Fig. 2: two peaks separated at x=2.
  // This checks evaluation of known tables, NOT automatic 3D path construction.
  const auto h = hierarchy();
  for (int sign : {-1, 1}) {
    TrilinearCancellation state(h);
    TrilinearCancellationTube child{0, 2,
        {{2, {2, 0, 0}, .5, 6.5}, {5, {3, 0, 0}, 0, 5}}};
    TrilinearCancellationTube parent{1, 2,
        {{2, {2, 0, 0}, .5, 6.5}, {8, {1, 0, 0}, 0, 8}}};
    if (sign < 0)
      for (auto *tube : {&child, &parent}) {
        for (auto &p : tube->points) { p.value *= -1; p.replacement *= -1; }
        std::reverse(tube->points.begin(), tube->points.end());
      }
    state.append({0, {}, {child, parent}});
    std::vector<double> original, modified;
    const double values[]{0, 8, 2, 5, 0};
    for (unsigned i = 0; i <= 4096; ++i) {
      const double x = i/1024.;
      const unsigned cell = std::min(unsigned(x), 3u);
      const double t = x - cell;
      const double v = (1 - t)*values[cell] + t*values[cell + 1];
      const unsigned zone = x > 2 && v > 2 ? 0 : 1;
      original.push_back(v);
      modified.push_back(sign*state.sample(zone, {x, 0, 0}, sign*v).value);
    }
    // Interval connectivity oracle: count above-level runs, without consulting
    // the lookup/interpolation/blending implementation for expected answers.
    const auto components = [](const auto &samples, double level) {
      unsigned count = 0;
      bool inside = false;
      for (auto value : samples) {
        const bool next = value > level;
        count += next && !inside;
        inside = next;
      }
      return count;
    };
    for (double level : {2.5, 3.5, 4.5}) {
      require(components(original, level) == 2 && components(modified, level) == 1,
              "Known gradient-reversal tables did not merge the two interval components");
    }
    // In this analytical section the sole surviving extremum is at x=1;
    // no new extrema or plateaus are allowed along the descending tube axis.
    for (unsigned i = 1; i <= 1024; ++i)
      require(modified[i] > modified[i - 1], "Known table created an ascending-axis extremum");
    for (unsigned i = 1025; i < modified.size(); ++i)
      require(modified[i] < modified[i - 1], "Known table created a descending-axis extremum");
  }
}
void materialAndRay() {
  MedicalVolume source;
  source.dimensions = {5, 3, 3};
  source.voxelToPatient = glm::mat4(1);
  source.voxelToPatient[0] = {2, 0, 0, 0};
  source.voxelToPatient[1] = {1, 3, 0, 0}; // Shear must affect tube distances.
  for (int z = 0; z < 3; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 5; ++x)
    source.density.push_back((x == 1 || x == 3) && y == 1 && z == 1 ? 100 : 0);
  const auto original = source.density;
  const auto tree = trilinearProductionTree(source);
  const TrilinearExploration exploration(tree, source);
  BranchTransfer transfer(exploration.hierarchy);
  TransferFunction global;
  for (unsigned i = 0; i < global.points.size(); ++i) {
    const float t = float(i)/(global.points.size() - 1);
    global.points[i] = {t, 0, 0, t};
  }
  const glm::dvec3 p(.75, 1, 1);
  const auto initial = trilinearMaterialSample(tree, exploration, transfer, global, p, 50, 100);
  TrilinearCancellation state(exploration.hierarchy);
  require(exploration.hierarchy.branches[initial.branch].parent >= 0, "Fixture needs a cancellable child");
  const auto patient = glm::dvec3(glm::dmat4(source.voxelToPatient)*glm::dvec4(p, 1));
  TrilinearCancellationTube t{unsigned(initial.branch), 2,
      {{0, patient, .25, 25}, {100, patient, .25, 25}}};
  state.append({unsigned(initial.branch), {}, {t}});
  const auto changed = trilinearMaterialSample(tree, exploration, transfer, global, p, 50, 100, &state);
  require(changed.hu == initial.hu && changed.hu == 75 && changed.displayValue == 25 &&
              changed.branch == initial.branch && changed.region.index == initial.region.index &&
              changed.transferSource == initial.transferSource && changed.cancellationBlend == 1,
          "Cancellation must transform display values, not original HU/ownership/TF source");
  near(changed.optical.a, .25, "Material TF did not use transformed scalar");
  const auto empty = TrilinearCancellation(exploration.hierarchy);
  TrilinearRaySettings settings;
  settings.stepMm = .1;
  settings.cancellation = &state;
  const auto modified = trilinearRay(tree, exploration, transfer, global, {-1, 1, 1}, {1, 0, 0}, settings);
  settings.cancellation = &empty;
  const auto untouched = trilinearRay(tree, exploration, transfer, global, {-1, 1, 1}, {1, 0, 0}, settings);
  require(modified.transmittance > untouched.transmittance,
          "Existing CPU ray composition ignored cancellation material");
  require(state.undo(), "Material cancellation undo failed");
  const auto restored = trilinearMaterialSample(tree, exploration, transfer, global, p, 50, 100, &state);
  require(restored.optical == initial.optical && restored.displayValue == 75 && source.density == original,
          "Undo failed to restore canonical material or original CT was changed");
  const TrilinearExploration other(tree, source);
  const TrilinearCancellation wrong(other.hierarchy);
  rejects([&] { trilinearMaterialSample(tree, exploration, transfer, global, p, 50, 100, &wrong); });
}
} // namespace
int main() {
  try {
    tableAndBlend();
    compositionAndUndo();
    strongestTube();
    invalidInputs();
    analyticReversal();
    materialAndRay();
    std::cout << "PASS scalar-indexed tubes, Weber blend, nested scale-bias, canonical undo and existing CPU material/ray\n";
    return 0;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
