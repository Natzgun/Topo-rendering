#include "../src/medical/TrilinearCellKernel.hpp"
#include "../src/medical/TrilinearExact.hpp"
#include "topology/medical/TrilinearBand.hpp"
#include <algorithm>
#include <chrono>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
using namespace topology;
using namespace topology::detail;
namespace {
double directSeconds = 0, referenceSeconds = 0;
void require(bool condition, const char *message) { if (!condition) throw std::runtime_error(message); }
void check(const std::array<float, 8> &v) {
  std::array<double, 8> doubles; std::copy(v.begin(), v.end(), doubles.begin());
  const TrilinearCell cell(doubles);
  const bool constant = std::all_of(v.begin(), v.end(), [&](float a) { return a == v[0]; });
  require(trilinearCellNeedsInterior(v) == (!constant && !trilinearBodyStationaryValues(cell).empty()),
          "Exact fixed-width stationary filter disagrees with arbitrary precision");
  const auto start = std::chrono::steady_clock::now();
  const auto kernel = trilinearCellKernel(v);
  const auto middle = std::chrono::steady_clock::now();
  const auto reference = trilinearCellKernelReference(v);
  const auto finish = std::chrono::steady_clock::now();
  directSeconds += std::chrono::duration<double>(middle - start).count();
  referenceSeconds += std::chrono::duration<double>(finish - middle).count();
  require(kernel.values.size() == reference.values.size() && kernel.edges.size() == reference.edges.size(),
          "Direct local kernel differs from the independent quotient size");
  const auto signatures = [](const auto &k) {
    std::vector<unsigned> degrees(k.values.size());
    for (const auto &edge : k.edges) { ++degrees[edge[0]]; ++degrees[edge[1]]; }
    std::vector<std::pair<ExactRoot, unsigned>> signatures;
    for (unsigned i = 0; i < k.values.size(); ++i) signatures.push_back({k.values[i], degrees[i]});
    std::sort(signatures.begin(), signatures.end(), [](const auto &a, const auto &b) {
      const int sign = compare(a.first, b.first);
      return sign ? sign < 0 : a.second < b.second;
    });
    return signatures;
  };
  const auto directSignatures = signatures(kernel), referenceSignatures = signatures(reference);
  for (unsigned i = 0; i < directSignatures.size(); ++i)
    require(compare(directSignatures[i].first, referenceSignatures[i].first) == 0 &&
                directSignatures[i].second == referenceSignatures[i].second,
            "Direct local kernel changed a critical/portal signature");
  auto levels = kernel.values;
  std::sort(levels.begin(), levels.end(), [](const auto &a, const auto &b) { return compare(a, b) < 0; });
  levels.erase(std::unique(levels.begin(), levels.end(), [](const auto &a, const auto &b) { return compare(a, b) == 0; }), levels.end());
  std::vector<Rational> queries;
  for (const auto &level : levels) if (level.b == 0) queries.push_back(level.a);
  for (unsigned i = 1; i < levels.size(); ++i) queries.push_back(trilinearBetweenValues(levels[i - 1], levels[i]));
  const auto range = std::minmax_element(v.begin(), v.end());
  for (const auto &level : queries) for (bool upper : {false, true}) {
    std::vector<unsigned> parent(kernel.values.size()); std::iota(parent.begin(), parent.end(), 0);
    const auto root = [&](unsigned a) { while (parent[a] != a) a = parent[a]; return a; };
    const auto active = [&](unsigned a) { const int s = compare(kernel.values[a], {level, 0, 0}); return upper ? s >= 0 : s <= 0; };
    for (const auto &edge : kernel.edges) if (active(edge[0]) && active(edge[1])) parent[root(edge[0])] = root(edge[1]);
    std::vector<unsigned> referenceParent(reference.values.size());
    std::iota(referenceParent.begin(), referenceParent.end(), 0);
    const auto referenceRoot = [&](unsigned a) {
      while (referenceParent[a] != a) a = referenceParent[a];
      return a;
    };
    const auto referenceActive = [&](unsigned a) {
      const int sign = compare(reference.values[a], {level, 0, 0});
      return upper ? sign >= 0 : sign <= 0;
    };
    for (const auto &edge : reference.edges) if (referenceActive(edge[0]) && referenceActive(edge[1]))
      referenceParent[referenceRoot(edge[0])] = referenceRoot(edge[1]);
    std::vector<std::pair<unsigned, unsigned>> portals;
    for (unsigned corner = 0; corner < 8; ++corner)
      portals.emplace_back(kernel.corners[corner], reference.corners[corner]);
    for (int face = 0; face < 6; ++face) {
      require((kernel.faces[face] >= 0) == (reference.faces[face] >= 0), "Direct kernel lost a shared face portal");
      if (kernel.faces[face] >= 0) portals.emplace_back(kernel.faces[face], reference.faces[face]);
    }
    for (const auto &a : portals) for (const auto &b : portals) if (active(a.first) && active(b.first))
      require((root(a.first) == root(b.first)) == (referenceRoot(a.second) == referenceRoot(b.second)),
              "Direct/reference kernels disagree on corner/face portal connectivity");
    const auto exact = trilinearBandConnectivity(cell, upper ? level : binary(*range.first),
                                                upper ? binary(*range.second) : level);
    for (unsigned a = 0; a < 8; ++a) for (unsigned b = 0; b < 8; ++b)
      if (active(kernel.corners[a]) && active(kernel.corners[b])) {
        const unsigned ea = (a >> 1), eb = (b >> 1);
        require((root(kernel.corners[a]) == root(kernel.corners[b])) ==
                    (exact.component[ea] == exact.component[eb]), "Cell kernel has incorrect filtration connectivity");
      }
  }
}
}
int main() {
  try {
    for (float invalid : {std::numeric_limits<float>::infinity(), std::numeric_limits<float>::quiet_NaN()}) {
      std::array<float, 8> v{};
      v[0] = invalid;
      bool refused = false;
      try { trilinearCellNeedsInterior(v); }
      catch (const std::invalid_argument &) { refused = true; }
      require(refused, "Nonfinite kernel input was accepted by a fast path");
    }
    for (unsigned code = 0; code < 6561; ++code) {
      unsigned digits = code; std::array<float, 8> v; std::array<double, 8> doubles;
      for (unsigned i = 0; i < 8; ++i) { v[i] = int(digits % 3) - 1; doubles[i] = v[i]; digits /= 3; }
      const bool constant = std::all_of(v.begin(), v.end(), [&](float a) { return a == v[0]; });
      require(trilinearCellNeedsInterior(v) == (!constant && !trilinearBodyStationaryValues(TrilinearCell(doubles)).empty()),
              "Ternary filter disagrees with exact stationary enumeration");
      check(v);
    }
    check({.25f, -.25f, -.25f, .25f, -.25f, .25f, .25f, -.25f});
    for (unsigned code = 0; code < 256; ++code) {
      std::array<float, 8> v;
      for (unsigned i = 0; i < 8; ++i) v[i] = (code >> i) & 1;
      check(v);
      for (auto &value : v) value = value ? 65535 : -65535;
      check(v);
    }
    unsigned state = 12318;
    for (unsigned i = 0; i < 64; ++i) {
      std::array<float, 8> v;
      for (auto &value : v) { state = state*1664525u + 1013904223u; value = int((state >> 16) % 131071) - 65535; }
      check(v);
    }
    std::cout << "PASS exact production cell kernels, filter bounds and filtration correspondence\n";
    std::cout << "Kernel-only seconds: direct " << directSeconds << "; reference " << referenceSeconds << '\n';
  } catch (const std::exception &error) { std::cerr << "FAIL: " << error.what() << '\n'; return 1; }
}
