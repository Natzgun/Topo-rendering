# Topology-controlled rendering

Contour mode supports persistence-based branch exploration, GPU classification
and inherited local transfer functions. This implements the exploration pipeline
of Weber et al., Sections III, V–VII, **adapted to our PL tetrahedral field**.

The separate [full-CT trilinear model](weber-trilinear-model.md) documents the
exact CPU reference tree, bounded branch measures and remaining scaling work. It is not yet a
trilinear contour-tree viewer mode and does not replace this PL pipeline.

## Explore branches

1. Choose **Contour tree (PL)** and open **DISPLAY → Branches...**.
2. Select a graph node/2D arc, a branch in the list, or right-click the slice/DVR.
   The branch is highlighted in the graph and slice; the DVR tints it gold.
3. Choose **Create local TF** to edit color and extinction independently.
   **Inherit TF** restores the closest ancestor's settings, falling back to the
   global TF. **Hide branch** zeros its local extinction.
4. Adjust **Minimum persistence** to group small branches into visible ancestors.
   Child overrides survive grouping and reappear when detail is restored.

The initial hierarchy targets at most 64 visible branches (unless the number of
disconnected components alone exceeds that). Set persistence to zero for full
detail. The graph suppresses degree-two display nodes and recomputes its layout.
The optional 3D graph supports node selection and branch highlighting.

Window/level acts on the analyzed scalar: HU for HU topology, mm for height
topology. The native slice remains HU grayscale. Disabling **PL branch rendering**
restores the global trilinear-HU DVR. Branch overrides are session-local and reset
when the organ, field or method is recomputed.

## Improve depth and reveal a focus

- HU views start with an illustrative soft-tissue preset. **DVR quality... →
  Anatomical soft tissue** restores its TF, window/level, opacity and lighting;
  existing local branch overrides remain. **Basic lighting** resets quality
  settings only, not the TF or window/level. The preset button is disabled for
  height fields.
- The default favors interaction: smooth local lighting and half-voxel sampling,
  with shadows/AO off. **Detailed lighting (slower)** explicitly enables both
  secondary-ray effects and quarter-voxel sampling without editing the TF.
- **Interactive quality** temporarily uses one-voxel sampling and suspends
  shadows/AO while navigating the views, adjusting controls or playing a sweep.
  Requested quality returns after 150 ms without interaction; the viewport labels
  the preview. Focus settings and exact PL ownership are retained. DVR picking
  uses the same effective sampling settings as the displayed frame. Thin regions
  may be missed at coarser sampling; release the mouse to inspect at full quality,
  or disable adaptation. The header reports observed viewer FPS separately from
  analysis/loading time.
- Open **DVR quality...**, enable **Gradient lighting**, then optionally
  **Local volumetric shadows (slower)**. Shadow reach is in physical mm;
  ambient fill and shadow strength control how much detail remains in dark areas.
  Compare with lighting disabled to avoid confusing shadows with tissue boundaries.
- Select a node or branch, then open **ANALYSIS → Selection...**. These controls
  are shared by voxel-mask ROI, PL and native trilinear branch selection.
  **Focus + context** starts at a context extinction factor of 0.15, with optional
  desaturation. **Normal** restores full context; **Isolate region** hides all
  nonselected volume samples, including liver context and scalar-band overlays.
  Extinction factors are per-sample multipliers, not final image opacity.
- Enable **Reveal selected region** to reduce foreground occlusion.
  **Foreground transmittance** controls how much light should reach its first
  nontransparent sample along each intersecting view ray. Rays without such a
  sample are unchanged by reveal. **Context extinction** additionally scales all
  nonselected samples, including context behind the focus.
- Choosing **Normal** disables reveal and restores full context; **Clear ROI**
  removes selection. Quality presets retain selection controls. None of these
  controls moves anatomy, changes HU/masks, edits branch TF overrides or changes
  the native CT slice reference.

For a ray with foreground optical depth `tau`, focus revelation uses
`scale = min(1, -log(requestedTransmittance) / tau)`. A prepass measures `tau`
using the same PL classifier, TF, physical segment lengths, jitter and overlays
as the primary pass. This retains the maximum foreground extinction satisfying
the requested transmittance at the first focus sample. It is not a guarantee of
perceptual visibility throughout the target: its own opacity, color, internal
occlusion and finite sampling still matter. Picking uses the same adjustment.

Shadows integrate extinction at 12 samples toward the local light, bounded by the
volume box and a user-specified physical reach. They are an optional approximate
depth cue, not global illumination, ambient occlusion or cinematic path tracing.
Secondary rays use the TF/context extinction, not the view-ray-only reveal scale.
**Smooth lighting normals** uses physical-radius differences of a cached Gaussian
lighting field. Scalar values are coverage-weighted before filtering and
normalized when sampled, excluding background tissues from organ normals. Kernel
widths respect voxel spacing: sigma is half the coarsest spacing, at least 1 mm;
**Normal radius** controls the gradient sampling distance. Preprocessing runs once
per volume upload and adds an RG32F lighting texture plus temporary CPU buffers.
It changes shading only, never optical TF inputs, the PL classifier or native HU;
disable smooth normals to use the original gradient.
**Ambient occlusion** estimates local hemispherical
transmittance with four directions and four samples per direction; it is not
global illumination or the supplied paper's surface-SDF method. Both radii are in
mm. **Linear-light compositing** decodes TF colors from sRGB, integrates them in
linear light and encodes the result back to sRGB; the native slice is unaffected.

These approximations can darken relevant tissue; disable shadows/AO or raise
ambient fill when comparing anatomy. Fine sampling, smooth normals, shadows, AO
and focus revelation add sampling cost and are independently reversible.

**Smooth organ boundary** also works in PL mode: filtered organ coverage fades
extinction inward to zero at half coverage. It never assigns a branch outside
the occupied-cube domain. This reduces hard voxel steps, but can make thin
structures less visible or make the apparent outline smaller; disable it when
inspecting those regions. It does not smooth the segmentation or recover missing
CT detail. Picking and light rays use the same optical fade as the DVR; native
slices and exact PL classification remain unchanged.

### Relationship to the supplied papers

| Source | Implemented adaptation | Not implemented |
| --- | --- | --- |
| Weber et al. | PL branch classification, inherited TF, persistence display and linked selection | Trilinear cell topology, volume/hypervolume priorities, scalar tubes |
| Chan et al., 2009, *Perception-Based Transparency Optimization* | Explicit focus importance and controllable foreground transmission | Their visibility/shape/transparency energies, luminance calibration and iterative color/lighting optimization |
| Himmler and Günther, 2026, *Visibility Optimization for Direct and Indirect Volume Rendering* | View-dependent extinction reduction plus local shadow/AO depth cues | Variational spatial extinction solver, SDF deformation/redistancing, multigrid, their SDF-based AO and view/light joint optimization |
| Yang et al., 2026, *Cinematic rendering in CT angiography* | Motivation for readable depth, contextual color and comparison with source CT | Monte Carlo global illumination, clinical validation or diagnostic claims |

Ray marching remains the primary volume-integration method. Visibility control
and illumination are separate from that numerical integration choice; improved
depth does not require replacing it with Monte Carlo multiple scattering.

### Clinical boundary

**Research prototype, not validated for diagnosis or surgical planning.** The
current view shows one segmented organ, not a validated multi-organ/vessel/tumor
planning scene. Topological regions are not anatomical segmentations. The local
CT has approximately `0.703125 x 0.703125 x 5 mm` spacing: shading cannot recover
missing through-plane detail, and neither can cinematic rendering. The native
slice is an index-axis slice, not a complete anatomical MPR workflow.

Before clinical use, validate acquisition/orientation and segmentations against
source CT, add calibrated measurements and anatomical context, and evaluate task
accuracy with clinicians. Photorealism alone is not evidence of anatomical accuracy.

## Native and continuous ownership

`volumeContourSegmentation(volume, field, true)` retains the continuous domain;
set the volume's scalar field before calling. The default `false` retains only
the native-center partition.

- `voxelRegions[cropId]` identifies one node or open arc; background is `Outside`.
- `nodeVoxels` owns critical plateaus, including isolated constant components.
- `arcVoxels` owns regular centers strictly between the arc's critical values.
- Indices address the returned graph. `sourceIds[cropId]` retains original CT provenance.

Legacy `GraphNode::members` still includes incident-arc regions for node selection
and may overlap. Do not use those selection ROIs as a partition. A region may
contain no native centers even though it exists in the continuous PL field.

`segmentation.sample(cropIndexPosition)` locates one of the twelve tetrahedra of
an occupied voxel cube, interpolates its scalar barycentrically and follows the
contour-tree path between its lowest and highest vertices. Native centers are at
integer coordinates. Critical values resolve to nodes on that path, not to an
unrelated node with the same scalar value. Outside-domain queries return `Outside`.
At shared cube boundaries the first incident occupied cube in index order is used;
conforming faces share the same interpolant. Nonfinite positions return `Outside`.

This CPU reference uses O(graph size) temporary storage/work per query.
`interpolate` provides constant-time spatial lookup; `ContourBranches::locate`
walks parent/depth links with constant temporary storage and O(hierarchy depth)
work. Querying without retained data throws a logic error.

## Hierarchy and GPU representation

- Persistence orders valid leaf cancellations. A cancellation must preserve a
  monotone continuation through the saddle. Monotone degree-two vertices collapse;
  critical plateaus and non-binary saddles are retained without symbolic changes.
- Each connected component has a root; constant components have zero-length roots.
  Arcs partition into branches; critical nodes belong to the surviving parent.
  Degenerate extrema can attach branches at endpoints rather than interior saddles.
- Two nearest-fetch 3D textures store scalar/branch pairs at centers and corners.
  The shader interpolates scalars inside the same tetrahedra as the CPU and walks
  branch parents. It never interpolates labels or chooses the nearest voxel's TF.
- Buffer textures hold hierarchy records and sparse 512-entry TF tables. Missing
  local tables inherit; a global edit immediately affects all inheriting branches.
- Slice picking and ray picking execute the rendering classifier on the GPU.
  DVR picking selects the first sample whose integrated segment opacity is at
  least 0.01, including current sampling and selection attenuation. Thin or very
  transparent zones can be selected through the slice or graph instead.

PL rendering retains the occupied-cube domain; smooth-mask changes only its
optical coverage. With smooth normals disabled, branch lighting uses the
tetrahedron's scalar gradient transformed into physical patient space. Either
lighting mode preserves scalar values and classification.

## Remaining research scope

This is not a full reproduction of the paper: trilinear cell topology/body and
face saddles, volume/hypervolume priorities and scalar-changing tube simplification
(Sections IV/VII-B) are not implemented. Persistence grouping simplifies the
interface/TF inheritance, **not the scalar field or its topology**. Future tube
operations must use a derived field, never overwrite CT samples. Domain tunnels
remain rejected; no cycles are removed. Topological branches are not anatomical
segmentations. GPU/CPU float rounding can differ extremely close to critical values.

## Verification

`ctest --test-dir build --output-on-failure` includes partition coverage, exclusivity,
critical-value ownership, deterministic lookup, branch forest/display invariants,
TF inheritance/restoration and the existing PL level-set tests. With
`TOPOLOGY_TEST_GPU=ON`, GPU tests compare 600 sample positions against the CPU
reference, distinguish equal-HU branches, and check slice/DVR picking, transparency
and coarse ancestors. Additional regressions check shadow determinism/disable,
focus foreground transmittance, smooth normals, AO determinism and disable controls,
analytic sRGB compositing, sampling stability, transparent targets,
unoccluded targets, missed-ray picking and preservation of native slices/data.
`./build/contour_tests ct-org 2` additionally checks both fields on the local bladder.

`./build/transfer_rendering_tests /tmp/opencode/focus` saves synthetic occluded
and revealed comparisons. To save unlit, gradient-lit and shadowed views of the
same CT crop, plus the anatomical preset:

```sh
./build/transfer_rendering_tests ct-org /tmp/opencode/ct
```

For an identical-camera PL boundary comparison, add the organ label (for example,
bladder = 2); outputs end in `-pl-hard.ppm` and `-pl-soft.ppm`. A third output,
`-pl-faceted.ppm`, keeps the soft boundary but disables smooth lighting normals:

```sh
./build/transfer_rendering_tests ct-org /tmp/opencode/boundary 2
```

To measure rendering cost separately from data loading and topology construction:

```sh
./build/transfer_rendering_tests --benchmark ct-org 2
```

This reports the active GPU, upload time and median/max draw time for local
lighting, shadows and AO using the same rotating camera and a 730x327 viewport.
Each scenario warms up three frames and times seven with GPU completion. It
measures the DVR draw only, not full-viewer FPS, and is not part of CTest's
correctness checks. Compare runs on the same machine and dataset.
