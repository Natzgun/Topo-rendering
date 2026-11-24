# Topology-controlled rendering

Contour-tree rendering uses the **native trilinear HU field**. The former PL
tetrahedral constructor, classifier, GPU corner texture and medical viewer mode
have been removed. `--medical-mode contour` is no longer accepted.

## Explore branches

```sh
./build/topology_lab --ct --ct-dir ct-org --medical-mode trilinear
```

1. Adjust **Domain / ROI...**, then choose **Compute tree**.
2. Select a branch in the graph, slice or DVR. Selection is topological, not an
   anatomical label.
3. Edit its local TF, or inherit the ancestor/global TF. Grouping detail preserves
   saved local overrides; it does not change HU samples.
4. Use **ANALYSIS → Selection...** for focus/context, isolation and foreground
   revelation. Dataset guides and hybrid meshes remain independent references.

See [construction and branch UI](trilinear-production-tree.md),
[local CT exploration](medical-local-exploration.md), and
[joint region selection](medical-region-selection.md) for the current controls.

## Ownership and rendering contract

- The analyzed domain is `[0, dimensions-1]`, without half-voxel padding or
  label-induced holes. Cropping changes the domain, not its retained HU.
- `ContourRegion` identifies an outside sample, node or open arc.
  `TrilinearContourTree::vertexRegions` stores native-sample ownership;
  `ContourBranches` maps regions to branches.
- `trilinearProductionSample` evaluates the continuous field exactly and follows
  monotone endpoints through the reduced tree. Source data must outlive the tree.
- The GPU uses native ownership, hierarchy records and sparse local TF tables.
  It never interpolates branch IDs. Uncertified predicates are reported explicitly;
  supported CPU queries can resolve them exactly.
- Shading changes illumination, not scalar values or ownership. Native CT slice
  intensities remain independent of local TF edits.

See [GPU classification](trilinear-gpu.md) and the
[CPU ray reference](trilinear-ray-reference.md) for precision and query limits.

## Reveal a focus

For foreground optical depth `tau`, the renderer uses
`scale = min(1, -log(requestedTransmittance) / tau)`. The prepass uses the same
classifier, TF, physical segment lengths and overlays as the primary ray.
Rays without a nontransparent focus sample remain unchanged.

This controls foreground transmission, not perceptual visibility throughout a
target. Internal occlusion, color, opacity and finite sampling still matter.
Lighting and local shadow/AO approximations are not clinical evidence or global
illumination. **Research prototype: not validated for diagnosis or planning.**

## Verification

```sh
ctest --test-dir build --output-on-failure
```

With `TOPOLOGY_TEST_GPU=ON`, the rendering tests cover native ownership, local
TF inheritance, linked selection, focus revelation and hybrid composition.
`trilinear_viewer_smoke` exercises preview, caches, real UI interaction and
rejection of the removed PL command.

To measure draw cost separately from loading and tree construction:

```sh
./build/transfer_rendering_tests --benchmark ct-org 2
```

The benchmark reports GPU upload time and median/max draw time for a rotating
730×327 viewport, with three warm-up and seven timed frames. It does not measure
full-viewer FPS or prove whole-CT scalability.
