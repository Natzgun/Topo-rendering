# Topology-controlled rendering

The first implementation stage exposes `volumeContourSegmentation(volume, field)`
for the existing PL tetrahedral contour forest. It partitions **native voxel
centers**, not arbitrary ray samples. Set the volume's scalar field before calling.

- `voxelRegions[cropId]` identifies one node or open arc; background is `Outside`.
- `nodeVoxels` owns critical plateaus, including isolated constant components.
- `arcVoxels` owns regular centers strictly between the arc's critical values.
- Indices address the returned graph. `sourceIds[cropId]` retains original CT provenance.

Legacy `GraphNode::members` still includes incident-arc regions for node selection
and may overlap. Do not use those selection ROIs as a partition. A region may
contain no native centers even though it exists in the continuous PL field.

## Remaining stages

1. Classify continuous samples with a scalar interpolant consistent with the tree.
2. Build the hierarchical branch decomposition and simplification priorities.
3. Apply and inherit independent transfer functions per branch.
4. Select zones bidirectionally in the tree, slice and DVR.

The current DVR still uses trilinear HU and a global TF. The new native-center
partition is deliberately not connected to that shader: nearest-neighbor branch
IDs would not implement the continuous classification in Weber et al.,
*Topology-controlled Volume Rendering*, Sections III and V. Domain tunnels remain
rejected; no cycles are removed. Scalar-changing tube simplification is deferred
and must never overwrite the original CT.

## Verification

`ctest --test-dir build --output-on-failure` includes partition coverage, exclusivity,
critical-value ownership, deterministic lookup and the existing PL level-set tests.
`./build/contour_tests ct-org 2` additionally checks both fields on the local bladder.
