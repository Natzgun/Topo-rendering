#pragma once
#include <string>

namespace topology {
class VolumeRenderer;
namespace tests {
void boundaryTests(VolumeRenderer &renderer);
void benchmarkVolume(VolumeRenderer &renderer, const std::string &directory,
                     int label);
void compareAppearance(VolumeRenderer &renderer, const std::string &directory,
                       const std::string &prefix, int label);
} // namespace tests
} // namespace topology
