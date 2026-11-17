#pragma once
#include <string>

namespace topology {
class VolumeRenderer;
namespace tests {
void benchmarkVolume(VolumeRenderer &renderer, const std::string &directory,
                     int label);
} // namespace tests
} // namespace topology
