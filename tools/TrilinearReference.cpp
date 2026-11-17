#include "topology/medical/TrilinearContinuousMeasures.hpp"
#include <charconv>
#include <iomanip>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>

using namespace topology;
namespace {
std::size_t natural(const std::string &text) {
  std::size_t value = 0;
  const auto parsed = std::from_chars(text.data(), text.data() + text.size(), value);
  if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size())
    throw std::invalid_argument("Expected a nonnegative integer");
  return value;
}
std::string exact(const TrilinearCriticalValue &v) {
  if (v.b == 0 || v.d == 0) return v.a.str();
  return v.a.str() + "+(" + v.b.str() + ")*sqrt(" + v.d.str() + ")";
}
MedicalVolume example() {
  MedicalVolume volume; volume.dimensions = {5, 3, 3};
  for (int z = 0; z < 3; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 5; ++x)
    volume.density.push_back(y == 1 && z == 1 && (x == 1 || x == 3) ? 1 : 0);
  return volume;
}
} // namespace
int main(int argc, char **argv) {
  try {
    std::string directory, criterion = "volume";
    TrilinearRational threshold = 0;
    TrilinearMeasureLimits limits;
    std::optional<std::size_t> selected;
    for (int i = 1; i < argc; ++i) {
      const std::string argument = argv[i];
      if (argument == "--help") {
        std::cout << "Usage: trilinear_reference [--ct-dir DIR] [--criterion persistence|volume|hypervolume]\n"
                     "  [--threshold RATIONAL] [--max-boxes N] [--select BRANCH]\n"
                     "Default: analytical two-peak field. CPU correctness reference, not the viewer.\n";
        return 0;
      }
      if (i + 1 >= argc) throw std::invalid_argument("Missing argument value");
      const std::string value = argv[++i];
      if (argument == "--ct-dir") directory = value;
      else if (argument == "--criterion") criterion = value;
      else if (argument == "--threshold") threshold = TrilinearRational(value);
      else if (argument == "--max-boxes") limits.maxBoxes = natural(value);
      else if (argument == "--select") selected = natural(value);
      else throw std::invalid_argument("Unknown argument: " + argument);
    }
    if (criterion != "persistence" && criterion != "volume" && criterion != "hypervolume")
      throw std::invalid_argument("Expected persistence, volume or hypervolume criterion");
    if (threshold < 0) throw std::invalid_argument("Threshold must be nonnegative");
    const auto source = directory.empty() ? example() : loadMedicalVolume(directory);
    const auto tree = trilinearContourTree(TrilinearField(source));
    const TrilinearExploration exploration(tree, source);
    const auto measures = trilinearContinuousMeasures(tree, exploration, source, limits);
    const auto representatives = criterion == "persistence"
        ? exploration.representatives(TrilinearBranchCriterion::Persistence, threshold.convert_to<long double>())
        : trilinearContinuousRepresentatives(exploration, measures,
            criterion == "volume" ? TrilinearContinuousCriterion::Volume : TrilinearContinuousCriterion::Hypervolume,
            threshold);
    std::cout << "Bounded CPU reference; use trilinear_production for native construction.\n"
              << "Grid: " << source.dimensions.x << 'x' << source.dimensions.y << 'x' << source.dimensions.z
              << "; contour nodes: " << tree.nodes.size() << "; arcs: " << tree.arcs.size()
              << "; branches: " << exploration.hierarchy.branches.size() << '\n'
              << "Domain mm^3: " << measures.domainVolumeMm3 << "; unresolved mm^3: "
              << measures.unresolvedVolumeMm3 << "; tolerance reached: " << (measures.converged ? "yes" : "no") << '\n'
              << "branch parent persistence_HU support_mm^3 own_continuous_mm^3 subtree_continuous_mm^3 subtree_HU*mm^3 representative\n";
    std::cout << std::setprecision(12);
    for (unsigned b = 0; b < exploration.measures.size(); ++b) {
      const auto &m = measures.branches[b];
      std::cout << b << ' ' << exploration.hierarchy.branches[b].parent << ' '
                << exploration.measures[b].persistenceHu << ' ' << exploration.measures[b].ownVolumeMm3
                << " [" << m.ownVolume.lower << ',' << m.ownVolume.upper << "] ["
                << m.subtreeVolume.lower << ',' << m.subtreeVolume.upper << "] ["
                << exact(m.subtreeHypervolume.lower) << ',' << exact(m.subtreeHypervolume.upper)
                << "] " << representatives[b] << '\n';
    }
    const std::size_t branch = selected.value_or(exploration.measures.size() - 1);
    if (branch >= exploration.measures.size()) throw std::out_of_range("Selected branch does not exist");
    std::cout << "Selected branch: " << branch << "; native samples including descendants: "
              << exploration.selectNative(branch).size() << "; parent: " << exploration.parentOrSelf(branch) << '\n';
  } catch (const std::exception &error) {
    std::cerr << "Reference analysis refused: " << error.what() << '\n'; return 1;
  }
}
