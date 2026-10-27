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

## Continuous PL reference

Pass `retainSamples = true` to retain mesh vertices and their contour ownership.
`segmentation.sample(cropIndexPosition)` locates one of the twelve tetrahedra of
an occupied voxel cube, interpolates its scalar barycentrically and follows the
contour-tree path between its lowest and highest vertices. Native centers are at
integer coordinates. Critical values resolve to nodes on that path, not to an
unrelated node with the same scalar value. Outside-domain queries return `Outside`.
At shared cube boundaries the first incident occupied cube in index order is used;
conforming faces share the same interpolant. Nonfinite positions return `Outside`.

This is a CPU correctness reference with O(graph size) temporary storage and work
per query. The extra mesh data is opt-in. It is not yet a GPU classifier, does not
implement the paper's trilinear monotone-path algorithm, and does not change the
current DVR. Querying without retained data throws a logic error.

## Remaining stages

1. Port the verified PL classification to a rendering path using the same field.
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
