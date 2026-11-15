#include "topology/medical/LabelSurface.hpp"
#include <algorithm>
#include <iostream>
#include <stdexcept>

using namespace topology;
void require(bool condition, const char *message) {
  if (!condition) throw std::runtime_error(message);
}
int main() {
  const std::vector<uint8_t> single{1};
  const auto cube = labelSurface({1, 1, 1}, single);
  require(cube.size() == 36, "Single voxel must produce twelve triangles");
  glm::vec3 low(100), high(-100);
  for (std::size_t i = 0; i < cube.size(); i += 3) {
    const auto a = cube[i].position, b = cube[i+1].position, c = cube[i+2].position;
    require(glm::dot(glm::cross(b-a, c-a), a+b+c) > 0, "Surface winding must face outward");
  }
  for (const auto &v : cube) {
    low = glm::min(low, v.position); high = glm::max(high, v.position);
    require(v.label == 1, "Mesh must preserve its material label");
  }
  require(low == glm::vec3(-.5f) && high == glm::vec3(.5f), "Half-voxel registration mismatch");
  require(labelSurface({2, 1, 1}, {1, 1}).size() == 60, "Same-label internal faces must be removed");
  require(labelSurface({2, 1, 1}, {1, 2}).size() == 72, "Both distinct label boundaries must be preserved");
  require(labelSurface({2, 1, 1}, {0, 0}).empty(), "Background must not create geometry");
  require(single == std::vector<uint8_t>{1}, "Extraction must not change labels");
  bool budget = false, dimensions = false, labels = false;
  try { labelSurface({1, 1, 1}, {1}, 35); } catch (const std::length_error &) { budget = true; }
  try { labelSurface({2, 1, 1}, {1}); } catch (const std::invalid_argument &) { dimensions = true; }
  try { labelSurface({1, 1, 1}, {7}); } catch (const std::invalid_argument &) { labels = true; }
  require(budget && dimensions && labels, "Invalid extraction must fail explicitly");
  std::cout << "Label surface invariants passed\n";
}
