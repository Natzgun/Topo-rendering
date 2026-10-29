#include "../src/medical/TrilinearCellKernel.hpp"
#include "topology/medical/TrilinearField.hpp"
#include <chrono>
#include <iostream>

using namespace topology;
int main(int argc, char **argv) {
  try {
    const std::size_t stride = argc > 2 ? std::stoull(argv[2]) : 4093;
    if (!stride) throw std::invalid_argument("Audit stride must be positive");
    const auto source = loadMedicalVolume(argc > 1 ? argv[1] : "ct-org");
    const auto dims = source.dimensions - 1;
    const std::size_t count = std::size_t(dims.x)*dims.y*dims.z;
    std::size_t sampled = 0, interiors = 0, compiled = 0;
    double kernelSeconds = 0;
    const auto start = std::chrono::steady_clock::now();
    for (std::size_t id = 0; id < count; id += stride) {
      const glm::ivec3 p(id % dims.x, (id / dims.x) % dims.y, id / (std::size_t(dims.x)*dims.y));
      std::array<float, 8> values;
      for (unsigned i = 0; i < 8; ++i) {
        const auto q = p + glm::ivec3(i & 1, (i >> 1) & 1, (i >> 2) & 1);
        values[i] = source.density[(std::size_t(q.z)*source.dimensions.y + q.y)*source.dimensions.x + q.x];
      }
      if (detail::trilinearCellNeedsInterior(values)) {
        ++interiors;
        if (compiled < 16) {
          const auto begin = std::chrono::steady_clock::now();
          const auto kernel = detail::trilinearCellKernel(values);
          if (kernel.values.empty()) throw std::logic_error("Empty interior kernel");
          kernelSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
          ++compiled;
        }
      }
      ++sampled;
    }
    std::cout << "CELL AUDIT ONLY: no global contour tree is constructed.\n"
              << "Native grid " << source.dimensions.x << 'x' << source.dimensions.y << 'x' << source.dimensions.z
              << "; cells " << count << "; audit stride " << stride << "; sampled " << sampled
              << "; interior kernels " << interiors << "; compiled " << compiled
              << "; compilation seconds " << kernelSeconds << "; audit seconds "
              << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << '\n';
  } catch (const std::exception &error) { std::cerr << error.what() << '\n'; return 1; }
}
