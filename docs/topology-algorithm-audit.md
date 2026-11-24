# Which topology results are computed, and what they mean

> Historical audit (2026-10-31). The viewer now computes medical merge, split
> and Reeb with TTK instead of the algorithms described below. The current
> `topology_audit` reports TTK graph statistics and checks sample membership
> coverage on the rectangular ROI; it no longer checks the old six-neighbor
> filtration. See [the current method table](../README.md#ct-organs).

**Merge/split and sampled Mapper are data-derived. An exact Reeb extractor is
not implemented for the segmented tumor.** A successful render is not evidence
of mathematical correctness. This audit checks the discrete algorithms and
records the remaining extraction gap (2026-10-31).

## Reproduce without the viewer

```bash
cmake --build build --target topology_audit medical_tests topology_tests -j 3
ctest --test-dir build --output-on-failure -R '^(medical_invariants|topology_invariants|topology_audit_example)$'
./build/topology_audit dataset/LiST 2 hu
./build/topology_audit dataset/LiST 2 height
```

The audit flood-fills the original masked 6-neighbor graph at **every distinct
scalar threshold**, independently of the production union-find. It compares
sublevel/superlevel component counts with the corresponding forest. This can
be expensive on large organs; there is no threshold subsampling.

## Algorithm verdicts

| Path | Actual computation | Guarantee / limitation |
|---|---|---|
| `volumeMergeTree` | Sorted union-find sweep; simultaneous equal-valued plateaus | Exact component forest of the discrete 6-neighbor filtration, not a continuous PL/trilinear tree |
| `volumeMapper` | Connected components of sampled interval preimages; shared-voxel edges | Actual Mapper nerve graph for this sampled cover; edges do not certify continuous level-set connectivity |
| `MapperBuilder::build` | Same construction on mesh vertices and mesh adjacency | Computed from mesh samples, not continuous triangle clipping |
| `volumeBandGraph` / `reeb-preview` | Disjoint scalar bins, within-bin components, cross-bin voxel-adjacency edges | Finite-band quotient only; can create spurious cycles and skip bins across a large scalar jump |
| `analyticReebGraph` | Shape-specific, predefined vertices/edges | Teaching reference, not extraction from the current mesh; surface contour reference uses this graph too |

The merge tests now compare **which voxel pairs are connected**, not just how
many components exist. They exercise exhaustive small fields with plateaus,
masked 3D fields, and both sweep directions. Mapper tests check coverage,
maximal connected clusters and the exact shared-membership edge condition.
These tests support the discrete contract; they are not a proof of a continuous
Reeb implementation.

## Actual LiST case 8, label 2

The tumor mask contains **20,827 voxels in 7 face-connected components**.
This is not a count of tumors or a clinical classification. The liver is
display-only and is not part of these computations.

| Field | Levels | Merge nodes / edges | Split nodes / edges | Independent threshold comparisons |
|---|---:|---:|---:|---|
| HU, -62 to 159 | 191 | 1995 / 1988 | 2476 / 2469 | Both pass all 191 |
| Patient Z, about -229.6 to -104.6 mm | 81 | 13 / 6 | 17 / 10 | Both pass all 81 |

Every forest has 7 components and cycle rank zero. For HU, the maximum sublevel
component count is 464 (first at 11 HU); the maximum superlevel count is 608
(first at 76 HU). These describe intensity fragmentation, not tissue types.
Node membership is a branch region, not necessarily the entire component at a
chosen threshold; terminal plateau membership can overlap its branch region.

### Mapper sensitivity is substantial for HU

With overlap 0.35:

| Intervals | HU graph components | HU graph cycle rank | Height graph components / cycle rank |
|---:|---:|---:|---:|
| 8 | 286 | 24 | 7 / 0 |
| 16 | 2426 | 404 | 7 / 0 |
| 32 | 8650 | 14 | 7 / 0 |

The audit also sweeps overlap 0.20 and 0.45. Even height yields 8 graph
components at 32 intervals / overlap 0.20. A connected voxel edge may have
endpoints that never share an interval: the sampled nerve then disconnects.
Do not add artificial edges to make the picture look connected. For spatial
organization start with height; use HU for intensity heterogeneity and report
the cover parameters and sensitivity, not a single graph as anatomical truth.

### Reeb preview cannot measure the tumor's tunnels

At 16 bands the HU preview has **23,615 graph cycles**. A regression test also
produces a cycle on a filled, contractible 2×2 square. Thus these cycles cannot
be reported as anatomical tunnels. Conversely a tunnel need not appear as a
cycle for every scalar function, even with an exact Reeb algorithm.

The existing PL contour constructor rejects this tumor's cubical mask with
one independent tunnel. Keep that refusal; do not cut the mask or substitute
the band graph and call it exact.

## What remains before claiming exact Reeb analysis

1. Specify the domain/interpolant: discrete graph, cubical mask with a chosen
   continuous PL extension, or trilinear volume. Their Reeb graphs can differ.
2. Implement or integrate an extractor for that domain with critical-level
   connectivity, plateau handling, parallel arcs and cycles. Predefined shape
   graphs and denser scalar bands do not meet this requirement.
3. Verify sphere/torus/disconnected and degenerate cases, level-component
   correspondence, provenance/ROI mapping and independence from drawing layout.
4. Validate actual LiST results and expose scalar ranges, physical sizes and
   robust feature significance. Merge/split currently have no dedicated
   persistence-based simplification; node deletion is not such a method.

The viewer starts with **Display min. voxels = 32** for drawing performance (set
it to 0 to show the full graph), reports full versus
visible graph sizes separately, and warns when node deletion filters the
drawing. Rendering tests and actual LiST merge/split/Mapper/preview launches
pass; none of these establish an exact tumor Reeb graph or diagnostic validity.

## Verification receipt

Six focused tests passed (including contour and GPU regression checks):

```bash
ctest --test-dir build --output-on-failure -R '^(contour_invariants|medical_invariants|topology_invariants|topology_audit_example|transfer_rendering|trilinear_viewer_smoke)$'
for mode in merge split mapper reeb-preview; do
  ./build/topology_lab --ct --ct-dir dataset/LiST --organ 2 --medical-mode "$mode" --frames 2 || exit
done
```

All four viewer launches exited successfully. This audit can be rolled back
independently of LiST rendering: remove `tools/TopologyAudit.cpp` and its CMake
target/test, the new `MedicalTests.cpp` assertions, this report and README link,
and the filtering/count-label changes in `MedicalView.hpp`, `MedicalView.cpp`
and `MedicalDisplay.cpp`. No production topology construction was replaced.
