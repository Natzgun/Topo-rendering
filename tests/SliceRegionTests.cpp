#include "topology/medical/SliceRegion.hpp"
#include <iostream>

using namespace topology;
void require(bool value, const char *message) {
  if (!value) throw std::runtime_error(message);
}
int main() {
  // A ring, a different-label center, and a disconnected same-label island.
  const std::vector<uint8_t> labels{
      0,0,0,0,0,0,
      0,2,2,2,0,2,
      0,2,1,2,0,0,
      0,2,2,2,0,0};
  const auto original = labels;
  unsigned visits = 0;
  const auto labelAt = [&](glm::ivec3 p) {
    require(p.z == 7 && p.x >= 0 && p.x < 6 && p.y >= 0 && p.y < 4,
            "Flood fill read outside current native slice");
    ++visits;
    return labels[p.y*6+p.x];
  };
  const auto selected = sliceLabelComponent({6,4}, 7, {1,1}, labelAt);
  require(selected && selected->label == 2 && selected->samples == 8,
          "Guided selection did not isolate the connected label component");
  require(selected->bounds.low == glm::ivec3(1,1,7) &&
              selected->bounds.high == glm::ivec3(3,3,7), "Component bounds mismatch");
  require(!selected->contains({2,2,7}) && !selected->contains({5,1,7}) &&
              !selected->contains({1,1,6}) && !selected->contains({-1,1,7}),
          "Selection included a hole, another component, or another slice");
  const auto owners = sliceRegionMatches(selected->bounds, 3,
      [&](glm::ivec3 p) -> std::optional<unsigned> {
        if (!selected->contains(p)) return std::nullopt;
        return unsigned(p.x == 1 ? 0 : 2);
      });
  require(owners == std::vector<uint8_t>({1,0,1}), "Component linking included unrelated owners");
  require(sliceLabelComponent({6,4}, 7, {5,1}, labelAt)->samples == 1,
          "Disconnected same-label regions were merged");
  require(!sliceLabelComponent({6,4}, 7, {0,0}, labelAt), "Background became a selected component");
  const auto before = visits;
  require(!sliceLabelComponent({6,4}, 7, {-1,0}, labelAt) && visits == before,
          "Out-of-image click accessed label storage");
  const auto diagonal = sliceLabelComponent({2,2}, 0, {0,0}, [](glm::ivec3 p) -> uint8_t {
    return p.x == p.y ? 2 : 0;
  });
  require(diagonal->samples == 1, "Diagonal contact must not bridge components");
  bool rejected = false;
  try { sliceLabelComponent({0,4}, 7, {0,0}, labelAt); }
  catch (const std::invalid_argument &) { rejected = true; }
  require(rejected && labels == original, "Invalid dimensions accepted or source labels changed");
  std::cout << "Guided slice component and multi-owner linking passed\n";
}
