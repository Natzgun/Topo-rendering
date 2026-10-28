#pragma once
#include "topology/medical/Volume.hpp"

namespace topology {
// Lighting-only Gaussian field: x = coverage-weighted scalar, y = coverage.
// Filtering excludes background scalars and never mutates the native volume.
// Sigma is half the coarsest spacing (at least 1 mm), with per-axis kernels.
std::vector<glm::vec2> volumeLightingField(const OrganVolume &volume);
} // namespace topology
