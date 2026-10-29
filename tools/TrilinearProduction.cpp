#include "topology/medical/TrilinearContourTree.hpp"
#include <chrono>
#include <csignal>
#include <iostream>
#include <string>

using namespace topology;
namespace {
volatile std::sig_atomic_t interrupted = 0;
void interrupt(int) { interrupted = 1; }
MedicalVolume example() {
  MedicalVolume result; result.dimensions = {5, 3, 3};
  for (int z = 0; z < 3; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 5; ++x)
    result.density.push_back(y == 1 && z == 1 && (x == 1 || x == 3) ? 1 : 0);
  return result;
}
} // namespace
int main(int argc, char **argv) {
  try {
    std::string directory;
    for (int i = 1; i < argc; ++i) {
      const std::string argument = argv[i];
      if (argument == "--help") {
        std::cout << "Usage: trilinear_production [--ct-dir DIR]\n"
                     "Default: two-peak analytical field. SIGINT cancels construction.\n";
        return 0;
      }
      if (argument != "--ct-dir" || i + 1 == argc)
        throw std::invalid_argument("Expected --ct-dir DIR or --help");
      directory = argv[++i];
    }
    std::signal(SIGINT, interrupt);
    const auto source = directory.empty() ? example() : loadMedicalVolume(directory);
    TrilinearBuildOptions options;
    options.cancelled = [] { return interrupted != 0; };
    auto last = std::chrono::steady_clock::now();
    auto lastStage = TrilinearBuildStage::Ownership;
    options.progress = [&](auto p) {
      const auto now = std::chrono::steady_clock::now();
      if (p.stage != lastStage || p.completed == p.total || now - last > std::chrono::seconds(1)) {
        const char *names[]{"cells", "ordering", "join sweep", "split sweep", "combination", "ownership", "measures"};
        std::cerr << names[unsigned(p.stage)] << ": " << p.completed << '/' << p.total << '\n';
        last = now; lastStage = p.stage;
      }
    };
    const auto start = std::chrono::steady_clock::now();
    const auto tree = trilinearProductionTree(source, options);
    const auto sample = trilinearProductionSample(tree, glm::dvec3(source.dimensions - 1)/2.);
    std::cout << "Full native CT " << source.dimensions.x << 'x' << source.dimensions.y << 'x' << source.dimensions.z
              << "; nodes " << tree.nodes.size() << "; arcs " << tree.arcs.size()
              << "; owned native samples " << tree.vertexRegions.size()
              << "; center HU " << sample.value << "; seconds "
              << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << '\n';
  } catch (const std::exception &error) { std::cerr << error.what() << '\n'; return 1; }
}
