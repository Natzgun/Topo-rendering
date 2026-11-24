#include "topology/medical/ReferenceCase.hpp"
#include <optional>
#include "topology/medical/TrilinearContinuousMeasures.hpp"
#include "topology/medical/TrilinearRay.hpp"
#include <chrono>
#include <charconv>
#include <csignal>
#include <iostream>
#include <iomanip>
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
    bool explore = false;
    bool rayReference = false;
    std::vector<glm::dvec3> probes;
    MedicalSource files;
    std::optional<VolumeBox> box;
    TrilinearBuildOptions options;
    TrilinearKernelProfile profile;
    for (int i = 1; i < argc; ++i) {
      const std::string argument = argv[i];
      if (argument == "--help") {
        std::cout << "Usage: trilinear_production [--ct-dir DIR | --ct-file CT] [--analysis-field FIELD] [--box x0 y0 z0 x1 y1 z1] [--kernel-threads N] [--explore] [--profile] [--ray-reference] [--probe X Y Z]...\n"
                     "Default: two-peak analytical field. SIGINT cancels construction.\n";
        return 0;
      }
      if (argument == "--explore") { explore = true; continue; }
      if (argument == "--ray-reference") { rayReference = explore = true; continue; }
      if (argument == "--probe") {
        if (i + 3 >= argc) throw std::invalid_argument("Expected --probe X Y Z in native index coordinates");
        glm::dvec3 position;
        for (int axis = 0; axis < 3; ++axis) {
          const std::string value = argv[++i];
          std::size_t consumed = 0;
          position[axis] = std::stod(value, &consumed);
          if (consumed != value.size() || !std::isfinite(position[axis]))
            throw std::invalid_argument("Probe coordinates must be finite numbers");
        }
        probes.push_back(position);
        explore = true;
        continue;
      }
      if (argument == "--profile") {
        options.kernelProfile = [&](auto p) {
          profile = p;
          if (p.cells % (4096*256) && p.cells != 16) return;
          std::cerr << "kernel profile: " << p.cells << " cells, " << p.interiorCells << " interior; filter worker s "
                    << p.filterWorkerSeconds << "; kernel worker s " << p.kernelWorkerSeconds
                    << "; preparation wall s " << p.prepareWallSeconds << "; coordinator wall s "
                    << p.coordinatorWallSeconds << '\n';
        };
        continue;
      }
      if (argument == "--kernel-threads" && i + 1 < argc) {
        const std::string value = argv[++i];
        const auto parsed = std::from_chars(value.data(), value.data() + value.size(), options.kernelThreads);
        if (parsed.ec != std::errc{} || parsed.ptr != value.data() + value.size() ||
            !options.kernelThreads || options.kernelThreads > 64)
          throw std::invalid_argument("Expected --kernel-threads 1..64");
        continue;
      }
      if (argument == "--ct-file" && i + 1 < argc) { files.ctFile = argv[++i]; continue; }
      if (argument == "--analysis-field" && i + 1 < argc) { files.analysisField = argv[++i]; continue; }
      if (argument == "--box") {
        if (i + 6 >= argc) throw std::invalid_argument("Expected --box x0 y0 z0 x1 y1 z1 (upper bounds exclusive)");
        VolumeBox b;
        for (int a = 0; a < 3; ++a) b.low[a] = std::stoi(argv[++i]);
        for (int a = 0; a < 3; ++a) b.high[a] = std::stoi(argv[++i]);
        box = b;
        continue;
      }
      if (argument != "--ct-dir" || i + 1 == argc)
        throw std::invalid_argument("Expected --ct-dir DIR, --ct-file CT, --analysis-field FIELD, --box, "
                                    "--kernel-threads N, --explore, --profile, --ray-reference, --probe X Y Z or --help");
      directory = argv[++i];
    }
    std::signal(SIGINT, interrupt);
    files.directory = directory;
    auto source = directory.empty() && files.ctFile.empty() ? example() : loadMedicalSource(files);
    if (box) source = cropMedicalVolume(source, *box);
    if (!source.analysisField.empty()) std::cerr << "Analysis field: " << source.analysisField << '\n';
    std::cerr << "Kernel worker limit: " << (options.kernelThreads ? std::to_string(options.kernelThreads) : "auto (at most 8)") << '\n';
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
    if (options.kernelProfile)
      std::cout << "Kernel profile final: cells " << profile.cells << "; interior " << profile.interiorCells
                << "; filter worker seconds " << profile.filterWorkerSeconds << "; kernel worker seconds "
                << profile.kernelWorkerSeconds << "; preparation wall seconds " << profile.prepareWallSeconds
                << "; coordinator wall seconds " << profile.coordinatorWallSeconds << '\n';
    const auto sample = trilinearProductionSample(tree, glm::dvec3(source.dimensions - 1)/2.);
    std::cout << "Full native CT " << source.dimensions.x << 'x' << source.dimensions.y << 'x' << source.dimensions.z
              << "; nodes " << tree.nodes.size() << "; arcs " << tree.arcs.size()
              << "; owned native samples " << tree.vertexRegions.size()
              << "; center HU " << sample.value << "; seconds "
              << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << '\n';
    if (explore) {
      const auto begin = std::chrono::steady_clock::now();
      const TrilinearExploration exploration(tree, source, source.density.size(), options);
      const BranchTransfer transfer(exploration.hierarchy);
      // Full-domain tool: local and original indices coincide. No labels enter
      // classification. Emit exact HU and discrete identities, not colors.
      for (const auto &position : probes) {
        const auto material = trilinearMaterialSample(tree, exploration, transfer,
            TransferFunction::softTissue(), position, 40, 400);
        const auto patient = glm::dmat4(source.voxelToPatient)*glm::dvec4(position, 1);
        std::cout << std::setprecision(17) << "Probe local/original "
                  << position.x << ' ' << position.y << ' ' << position.z
                  << "; patient-mm " << patient.x << ' ' << patient.y << ' ' << patient.z
                  << "; HU " << material.hu << "; region-kind " << int(material.region.kind)
                  << "; region-id " << material.region.index
                  << "; branch " << material.branch << "; representative " << material.representative
                  << "; TF-source " << material.transferSource
                  << "; CPU exact; GPU not queried\n";
      }
      const auto continuous = trilinearContinuousMeasures(tree, exploration, source);
      std::cout << "Branches " << exploration.hierarchy.branches.size()
                << "; physical domain mm^3 " << continuous.domainVolumeMm3
                << "; unresolved continuous mm^3 " << continuous.unresolvedVolumeMm3
                << "; exploration seconds "
                << std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count() << '\n';
      if (rayReference) {
        auto origin = glm::dvec3(source.dimensions - 1)/2.;
        origin.x = -1;
        const auto ray = trilinearRay(tree, exploration, transfer, TransferFunction{}, origin, {1, 0, 0}, {}, options);
        std::cout << "CPU reference ray: samples " << ray.samples << "; length mm " << ray.distanceMm
                  << "; transmittance " << ray.transmittance << "; picked branch " << ray.firstBranch << '\n';
      }
    }
  } catch (const std::exception &error) { std::cerr << error.what() << '\n'; return 1; }
}
