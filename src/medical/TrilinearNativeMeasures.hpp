#pragma once
#include "topology/medical/TrilinearExploration.hpp"

namespace topology::detail {
void trilinearNativeMeasures(const TrilinearContourTree &tree, const MedicalVolume &source,
    const ContourBranches &hierarchy, std::vector<TrilinearBranchMeasures> &measures,
    std::vector<unsigned> &owners, const std::vector<long double> &attachments,
    long double voxelVolume, std::size_t maxSamples, const TrilinearBuildOptions &options);
} // namespace topology::detail
