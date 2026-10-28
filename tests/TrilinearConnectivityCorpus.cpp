#include "topology/medical/TrilinearConnectivity.hpp"
#include "topology/medical/TrilinearCellGraph.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace topology::tests {
namespace {
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
unsigned checkAxes(const TrilinearCell &cell, double level) {
  for (bool upper : {false, true}) {
    const auto reference = trilinearConnectivity(cell, level, upper);
    for (int axis = 0; axis < 2; ++axis) {
      const auto other = trilinearConnectivity(cell, level, upper, axis);
      require(reference.count == other.count && reference.component == other.component,
              "Exact corpus/audit projection directions disagree");
    }
  }
  return 6;
}
} // namespace
void connectivityCorpus() {
  // Exhaustive discrete degeneracy corpus, not an exhaustive set of real cells.
  for (unsigned code = 0; code < 6561; ++code) {
    auto digits = code;
    std::array<double, 8> values;
    for (auto &v : values) {
      v = int(digits % 3) - 1;
      digits /= 3;
    }
    checkAxes(TrilinearCell(values), 0);
  }
  // All 48 cube symmetries, with canonical corner labels remapped explicitly.
  unsigned state = 3812;
  for (unsigned trial = 0; trial < 8; ++trial) {
    std::array<double, 8> values;
    for (auto &v : values) {
      state = state*1664525u + 1013904223u;
      v = int((state >> 16) % 31) - 15;
    }
    for (bool upper : {false, true}) {
      const auto original = trilinearConnectivity(TrilinearCell(values), .5, upper);
      std::array<unsigned, 3> axes{0, 1, 2};
      do {
        for (unsigned reflection = 0; reflection < 8; ++reflection) {
          std::array<unsigned, 8> mapping;
          std::array<double, 8> transformed;
          for (unsigned i = 0; i < 8; ++i) {
            unsigned mapped = 0;
            for (unsigned a = 0; a < 3; ++a)
              mapped |= (((i ^ reflection) >> a) & 1) << axes[a];
            mapping[i] = mapped;
            transformed[i] = values[mapped];
          }
          const auto result = trilinearConnectivity(TrilinearCell(transformed), .5, upper);
          require(result.count == original.count, "Cube symmetry changed component count");
          for (unsigned a = 0; a < 8; ++a) {
            require((result.component[a] < 0) == (original.component[mapping[a]] < 0),
                    "Cube symmetry changed active corners");
            for (unsigned b = 0; b < 8; ++b)
              require((result.component[a] == result.component[b]) ==
                          (original.component[mapping[a]] == original.component[mapping[b]]),
                      "Cube symmetry changed corner equivalence");
          }
        }
      } while (std::next_permutation(axes.begin(), axes.end()));
    }
  }
  std::cout << "Exact corpus: 6561 ternary cells, both closed filtrations, three "
               "projections; 48 cube symmetries on eight seeded cells\n";
}
void auditExactConnectivity(const std::string &directory) {
  const auto volume = loadMedicalVolume(directory);
  const TrilinearField field(volume);
  const auto dims = volume.dimensions - 1;
  const auto count = std::size_t(dims.x)*dims.y*dims.z;
  unsigned sampled = 0, formerUnresolved = 0, queries = 0;
  for (std::size_t i = 0; i < count; i += 4093) {
    const glm::ivec3 p(i % dims.x, (i / dims.x) % dims.y,
                       i / (std::size_t(dims.x)*dims.y));
    const auto cell = field.cell(p);
    std::vector<double> levels;
    for (int corner = 0; corner < 8; ++corner)
      levels.push_back(cell.value({corner & 1, (corner >> 1) & 1, (corner >> 2) & 1}));
    std::sort(levels.begin(), levels.end());
    levels.erase(std::unique(levels.begin(), levels.end()), levels.end());
    queries += checkAxes(cell, (levels.front() + levels.back()) / 2);
    if (trilinearCellGraph(cell).status != CriticalPointStatus::Resolved) {
      ++formerUnresolved;
      const auto corners = levels;
      for (std::size_t j = 0; j < corners.size(); ++j) {
        levels.push_back(std::nextafter(corners[j], -std::numeric_limits<double>::infinity()));
        levels.push_back(std::nextafter(corners[j], std::numeric_limits<double>::infinity()));
        if (j)
          levels.push_back((corners[j - 1] + corners[j]) / 2);
      }
      for (double level : levels)
        queries += checkAxes(cell, level);
    }
    ++sampled;
  }
  std::cout << "Exact CT audit (stride 4093, not exhaustive): " << sampled
            << " cells, " << formerUnresolved << " formerly rejected; " << queries
            << " exact queries; zero projection disagreements\n";
}
} // namespace topology::tests
