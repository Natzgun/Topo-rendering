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
} // namespace
int main() {
  try {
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
