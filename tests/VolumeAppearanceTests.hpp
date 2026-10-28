#pragma once
#include <string>

namespace topology {
class VolumeRenderer;
namespace tests {
void boundaryTests(VolumeRenderer &renderer);
void compareAppearance(VolumeRenderer &renderer, const std::string &directory,
                       const std::string &prefix, int label);
} // namespace tests
} // namespace topology
