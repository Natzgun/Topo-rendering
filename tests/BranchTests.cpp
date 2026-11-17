#include "topology/graphics/BranchTransfer.hpp"
#include <iostream>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
Graph tree() {
  Graph g;
  for (float value : {0.f, 4.f, 6.f, 8.f, 9.f, 10.f, 5.f}) {
    GraphNode node;
    node.position = {0, value};
    g.nodes.push_back(node);
  }
  // Two nested split saddles and an isolated constant component.
  for (auto endpoints : {glm::uvec2(0, 1), glm::uvec2(1, 2), glm::uvec2(1, 3),
                         glm::uvec2(2, 4), glm::uvec2(2, 5)})
    g.edges.push_back({endpoints.x, endpoints.y, {}});
  return g;
}
void highDegreeTests() {
  constexpr unsigned leaves = 2048;
  for (float direction : {-1.f, 1.f}) {
    Graph g;
    g.nodes.resize(leaves + 2);
    for (unsigned i = 1; i <= leaves + 1; ++i) {
      g.nodes[i].position.y = i <= leaves ? direction * i : -direction * (leaves + 1);
      g.edges.push_back({0, i, {}});
    }
    std::size_t comparisons = 0;
    const ContourBranches branches(g, [&](unsigned a, unsigned b) {
      return std::abs(g.nodes[a].position.y - g.nodes[b].position.y);
    }, [&](unsigned a, unsigned b) {
      ++comparisons;
      return g.nodes[a].position.y < g.nodes[b].position.y;
    });
    require(comparisons < 32 * g.edges.size(),
            "High-degree branch pruning must use linear height comparisons");
    require(branches.branches.size() == leaves,
            "High-degree saddle must retain all branches");
    const unsigned root = branches.nodeBranch[leaves + 1];
    require(branches.branches[root].parent < 0 &&
                branches.nodeBranch[0] == root &&
                branches.nodeBranch[leaves] == root,
            "Unique continuation and surviving extremum must belong to the root");
    for (unsigned i = 1; i < leaves; ++i) {
      const unsigned child = branches.nodeBranch[i];
      require(branches.branches[child].parent == int(root) &&
                  branches.arcBranch[i - 1] == child,
              "Pruned leaves must preserve parent and arc ownership");
    }
  }
}
void directionalCostsTests() {
  for (float sign : {-1.f, 1.f}) for (bool reverse : {false, true}) {
    Graph g;
    for (float height : {0.f, 2.f, 3.f, 4.f, 5.f}) {
      GraphNode n; n.position.y = sign*height; g.nodes.push_back(n);
    }
    g.edges = {{0, 1, {}}, {1, 2, {}}, {1, 3, {}}, {3, 4, {}}};
    std::vector<ContourPruningCost> costs{{500, 500}, {100, 100}, {1, 100}, {50, 100}};
    if (reverse) for (unsigned e = 0; e < g.edges.size(); ++e) {
      std::swap(g.edges[e].from, g.edges[e].to);
      std::swap(costs[e].towardFrom, costs[e].towardTo);
    }
    const auto persistence = [&](unsigned a, unsigned b) {
      return std::abs(g.nodes[a].position.y - g.nodes[b].position.y);
    };
    const auto less = [&](unsigned a, unsigned b) { return g.nodes[a].position.y < g.nodes[b].position.y; };
    const ContourBranches ordinary(g), geometric(g, persistence, less, {}, costs);
    require(ordinary.branches.front().extremum == 2 &&
                geometric.branches.front().extremum == 4,
            "Directional construction must change pruning, not just representatives");
    require(geometric.branches.front().pruningPriority == 1 &&
                geometric.branches.front().persistence == 3 &&
                geometric.branches.front().arcs.size() == 2,
            "Reduction must inherit the cost at the saddle, retaining HU persistence");
    require(geometric.branches.front().parent >= 0,
            "Geometric pruning must retain branch ancestry");
    costs.front().towardFrom = -1;
    bool rejected = false;
    try { ContourBranches invalid(g, persistence, less, {}, costs); }
    catch (const std::invalid_argument &) { rejected = true; }
    require(rejected, "Invalid geometric costs must be rejected");
  }
}
} // namespace
int main() {
  try {
    highDegreeTests();
    directionalCostsTests();
    const auto graph = tree();
    const ContourBranches b(graph), repeated(graph);
    require(b.arcBranch == repeated.arcBranch &&
                b.nodeBranch == repeated.nodeBranch,
            "Branch IDs must be deterministic");
    unsigned roots = 0;
    std::vector<unsigned> covered(graph.edges.size());
    for (unsigned i = 0; i < b.branches.size(); ++i) {
      const auto &branch = b.branches[i];
      roots += branch.parent < 0;
      if (branch.parent >= 0) {
        require(unsigned(branch.parent) > i &&
                    branch.depth == b.branches[branch.parent].depth + 1,
                "Parent ordering/depth invariant broken");
        require(b.nodeBranch[branch.saddle] == unsigned(branch.parent),
                "Saddle must belong to the parent branch");
      }
      for (unsigned arc : branch.arcs) {
        ++covered[arc];
        require(b.arcBranch[arc] == i,
                "Arc ownership disagrees with branch paths");
      }
    }
    require(roots == graph.componentCount(),
            "Forest needs one root per component");
    for (unsigned count : covered)
      require(count == 1, "Branches must partition arcs");
    const unsigned child = b.nodeBranch[4], root = b.nodeBranch[0];
    require(child != root && b.branches[child].parent >= 0,
            "Fixture lacks hierarchy");
    BranchTransfer tf(b);
    require(tf.source(child, b) == -1, "Default TF must be global");
    tf.overrides[root] = TransferFunction{};
    require(tf.source(child, b) == int(root),
            "Ancestor TF must reach descendants");
    tf.overrides[child] = TransferFunction{};
    tf.overrides[child]->points[0] = {0, 1, 0, .5f};
    require(tf.source(child, b) == int(child),
            "Local override must beat inheritance");
    tf.representative = b.representatives(1000);
    std::vector<unsigned> nodeIds, edgeBranches;
    const auto display =
        b.display(graph, tf.representative, nodeIds, edgeBranches);
    require(display.nodes.size() == 3 && display.edges.size() == 1 &&
                display.componentCount() == 2,
            "Coarse display must collapse regular nodes and preserve isolated "
            "roots");
    require(edgeBranches.size() == 1 && edgeBranches[0] == root,
            "Coarse graph picking must retain original branch IDs");
    require(tf.representative[child] == root &&
                tf.source(child, b) == int(root),
            "Collapsed child must use displayed ancestor TF");
    tf.representative = b.representatives(0);
    require(tf.source(child, b) == int(child) &&
                tf.overrides[child]->points[0].g == 1,
            "Restoring detail must preserve local edits");
    tf.overrides[child].reset();
    require(tf.source(child, b) == int(root), "Reset must restore inheritance");
    const auto constant = b.nodeBranch[6];
    require(b.branches[constant].arcs.empty() &&
                b.branches[constant].parent < 0,
            "Constant component needs its own zero-length root");
    auto cyclic = graph;
    cyclic.edges.push_back({0, 5, {}});
    bool rejected = false;
    try {
      ContourBranches invalid(cyclic);
    } catch (const std::invalid_argument &) {
      rejected = true;
    }
    require(rejected, "Cyclic input must not become a branch hierarchy");
    Graph chain = graph;
    chain.nodes.resize(3);
    chain.edges = {{0, 1, {}}, {1, 2, {}}};
    const ContourBranches collapsed(chain);
    require(collapsed.branches.size() == 1 &&
                collapsed.branches[0].arcs.size() == 2,
            "Monotone degree-two input must collapse into one branch");
    std::cout << "PASS branch ownership, forest roots, persistence grouping "
                 "and TF inheritance\n";
  } catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
