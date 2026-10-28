#include "topology/medical/TrilinearCellGraph.hpp"
#include "topology/medical/TrilinearConnectivity.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
struct Components {
  std::vector<unsigned> parent;
  explicit Components(unsigned n) : parent(n) {
    std::iota(parent.begin(), parent.end(), 0);
  }
  unsigned root(unsigned i) {
    return parent[i] == i ? i : parent[i] = root(parent[i]);
  }
  void join(unsigned a, unsigned b) { parent[root(a)] = root(b); }
};
template <class F> TrilinearCell analytic(F f) {
  std::array<double, 8> values;
  for (int i = 0; i < 8; ++i)
    values[i] = f(glm::dvec3(i & 1, (i >> 1) & 1, (i >> 2) & 1));
  return TrilinearCell(values);
}
unsigned graphComponents(const TrilinearCellGraph &graph, double level,
                         bool upper) {
  Components sets(graph.vertices.size());
  const auto active = [&](unsigned i) {
    const auto value = graph.vertices[i].event.value;
    return upper ? value >= level : value <= level;
  };
  for (auto edge : graph.edges)
    if (active(edge[0]) && active(edge[1]))
      sets.join(edge[0], edge[1]);
  unsigned count = 0;
  for (unsigned i = 0; i < sets.parent.size(); ++i)
    count += active(i) && sets.root(i) == i;
  return count;
}
// Independent sampled-field oracle: no saddle solver/graph used to connect the
// lattice. This is a resolution-limited sanity check, not an exact certificate.
void compareLattice(const TrilinearCell &cell, double level) {
  constexpr unsigned n = 33, total = n*n*n;
  const auto graph = trilinearCellGraph(cell);
  require(graph.status == CriticalPointStatus::Resolved,
          "Oracle fixture unexpectedly unresolved");
  std::vector<double> values(total);
  for (unsigned i = 0; i < total; ++i)
    values[i] = cell.value(glm::dvec3(i % n, (i / n) % n, i / (n*n)) /
                           double(n - 1));
  for (bool upper : {false, true}) {
    const auto exact = trilinearConnectivity(cell, level, upper);
    Components lattice(total), local(graph.vertices.size());
    const auto active = [&](double v) { return upper ? v >= level : v <= level; };
    for (unsigned i = 0; i < total; ++i)
      if (active(values[i]))
        for (unsigned step : {1u, n, n*n})
          if ((i / step) % n != n - 1 && active(values[i + step]))
            lattice.join(i, i + step);
    for (auto edge : graph.edges)
      if (active(graph.vertices[edge[0]].event.value) &&
          active(graph.vertices[edge[1]].event.value))
        local.join(edge[0], edge[1]);
    for (unsigned a = 0; a < 8; ++a)
      for (unsigned b = 0; b < 8; ++b) {
        const auto index = [](unsigned corner) {
          return (n - 1)*((corner & 1) + n*((corner >> 1) & 1) +
                          n*n*((corner >> 2) & 1));
        };
        if (active(values[index(a)]) && active(values[index(b)]))
          require((local.root(a) == local.root(b)) ==
                      (lattice.root(index(a)) == lattice.root(index(b))) &&
                      (exact.component[a] == exact.component[b]) ==
                      (lattice.root(index(a)) == lattice.root(index(b))),
                  "Local/exact graph and sampled field disagree on connectivity");
      }
  }
}
void connectivityTests() {
  const auto face = analytic([](glm::dvec3 p) {
    return (p.x - .5)*(p.y - .5) + p.z;
  });
  const auto fg = trilinearCellGraph(face);
  require(fg.status == CriticalPointStatus::Resolved &&
              graphComponents(fg, -.05, false) == 2 &&
              graphComponents(fg, .05, false) == 1,
          "Bilinear face event failed to join two sublevel components");
  const auto body = analytic([](glm::dvec3 p) {
    p -= .5;
    return p.x*p.y + p.x*p.z + p.y*p.z;
  });
  const auto bg = trilinearCellGraph(body);
  require(bg.status == CriticalPointStatus::Resolved &&
              graphComponents(bg, .05, true) == 2 &&
              graphComponents(bg, -.05, true) == 1,
          "Interior event failed to join two superlevel components");
  const auto pair = analytic([](glm::dvec3 p) {
    p -= .5;
    return p.x*p.y*p.z - .04*(p.x + p.y + p.z);
  });
  for (const auto &cell : {face, body, pair})
    for (double level : {-.05, .05})
      compareLattice(cell, level);
  for (double level : {-.02, 0., .02})
    compareLattice(pair, level);
  const auto line = analytic([](glm::dvec3 p) {
    return (p.x - .5)*(p.y - .5);
  });
  const auto unresolved = trilinearCellGraph(line);
  require(unresolved.status != CriticalPointStatus::Resolved &&
              unresolved.vertices.empty() && unresolved.edges.empty(),
          "Unresolved cell must not expose a fallback topology graph");
  const auto constant = analytic([](glm::dvec3) { return 7.; });
  const auto plateau = trilinearCellGraph(constant);
  require(plateau.status == CriticalPointStatus::Resolved &&
              graphComponents(plateau, 7, false) == 1 &&
              graphComponents(plateau, 7, true) == 1,
          "Constant cell must remain one connected plateau");
  // Reproducible unresolved samples from CT-ORG; no dataset needed for these
  // safety regressions. Do not silently substitute a corner-only graph.
  for (const auto &cell : {
           TrilinearCell({-999, -999, -1003, -998, -995, -1000, -995, -1000}),
           TrilinearCell({-90, -88, -95, -89, -89, -93, -81, -93})}) {
    const auto graph = trilinearCellGraph(cell);
    require(graph.status != CriticalPointStatus::Resolved && graph.edges.empty(),
            "Unresolved real-CT cell exposed a usable connectivity graph");
  }
}
void audit(const std::string &directory) {
  const auto volume = loadMedicalVolume(directory);
  const TrilinearField field(volume);
  const auto dims = volume.dimensions - 1;
  const auto count = std::size_t(dims.x)*dims.y*dims.z;
  std::array<unsigned, 3> states{};
  unsigned sampled = 0;
  for (std::size_t i = 0; i < count; i += 4093) {
    const glm::ivec3 p(i % dims.x, (i / dims.x) % dims.y,
                       i / (std::size_t(dims.x)*dims.y));
    const auto cell = field.cell(p);
    const auto graph = trilinearCellGraph(cell);
    if (graph.status != CriticalPointStatus::Resolved &&
        states[static_cast<unsigned>(graph.status)] == 0) {
      std::cout << "First status " << static_cast<int>(graph.status) << " at ("
                << p.x << ',' << p.y << ',' << p.z << "), corners:";
      for (int corner = 0; corner < 8; ++corner)
        std::cout << ' ' << cell.value({corner & 1, (corner >> 1) & 1,
                                       (corner >> 2) & 1});
      std::cout << '\n';
    }
    ++states[static_cast<unsigned>(graph.status)];
    ++sampled;
  }
  std::cout << "CT cell audit (stride 4093, not exhaustive): " << sampled
            << " sampled; " << states[0] << " resolved, " << states[1]
            << " degenerate, " << states[2] << " uncertain\n";
}
void variedConnectivityTests() {
  unsigned state = 7283, comparisons = 0;
  for (unsigned trial = 0; trial < 24; ++trial) {
    std::array<double, 8> values;
    for (auto &v : values) {
      state = state*1664525u + 1013904223u;
      v = double(state >> 16) / 65535;
    }
    const TrilinearCell cell(values);
    const auto graph = trilinearCellGraph(cell);
    require(graph.status == CriticalPointStatus::Resolved,
            "Seeded generic fixture unexpectedly unresolved");
    const auto bounds = std::minmax_element(values.begin(), values.end());
    const auto span = *bounds.second - *bounds.first;
    for (double fraction : {.3, .7}) {
      const double level = *bounds.first + fraction*span;
      // A finite lattice is not an oracle arbitrarily close to a critical
      // level. Analytical event tests above check the actual transitions.
      const bool close = std::any_of(graph.vertices.begin(), graph.vertices.end(),
          [&](const auto &v) { return std::abs(v.event.value - level) < .04*span; });
      if (!close) {
        compareLattice(cell, level);
        ++comparisons;
      }
    }
  }
  require(comparisons >= 12, "Too few independent lattice comparisons");
}
} // namespace
int main(int argc, char **argv) {
  try {
    connectivityTests();
    variedConnectivityTests();
    if (argc == 2)
      audit(argv[1]);
    std::cout << "PASS local trilinear graph fixtures and sampled connectivity\n";
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
}
