# Topology Lab

C++ / OpenGL viewer for surface topology and segmented CT organs, with linked
graphs, direct volume rendering (DVR), and CT slices.

## Build and run

Requires C++17, CMake 3.20+, OpenGL, GLFW 3, GLM, zlib, OpenSSL Crypto, pkg-config, and
Boost.Multiprecision headers (no compiled Boost library is needed).
Dear ImGui is bundled in `vendor/imgui`.
On Fedora, the cache's SHA-256 dependency needs `openssl-devel`.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug
cmake --build build -j 4
./build/topology_lab
```

Shader paths are resolved at build time. Keep `shaders/` available and
reconfigure after moving the project.

### Trilinear research reference

```bash
./build/trilinear_reference --criterion volume --threshold 9 --select 0
./build/trilinear_reference --criterion volume --threshold 9 --max-boxes 0
```

These run an analytical two-peak example: exact contour tree, branch hierarchy,
continuous volume/integral bounds, detail criterion and parent selection.
The second command preserves unresolved branches rather than hiding them.
This is a CPU correctness reference, **not a new viewer mode or a scalable full-CT
preprocessor**. See [delivery boundaries](docs/weber-trilinear-model.md).

The separate event-driven implementation is available as
`./build-core/trilinear_production --ct-dir ct-org` and in the viewer with
`--ct --medical-mode trilinear`. See [construction and branch UI](docs/trilinear-production-tree.md)
for exact lookup, memory limits, cancellation and the pending full-CT acceptance gate.
The [native GPU path](docs/trilinear-gpu.md) now applies local/inherited TFs to
trilinear rays and links tree/slice/3D selection. Uncertified samples are explicit;
full-CT memory/performance acceptance is still pending.

## Teaching surfaces

The scalar field is `f(x,y,z) = y`, independent of the camera.

| Surface | Reference graph |
|---|---|
| Vertical torus | One cycle with two tails |
| Sphere | An interval |
| Horizontal torus | One cycle; parallel edges must remain distinct |
| Branched torus | One cycle with upper branches; critical heights are approximate |
| Twin peaks | Y-shaped contour tree on a deformed genus-zero sphere |

Reeb and contour references are predefined, **not general mesh extraction**.
Level-set cuts and Mapper are computed from the mesh. Mapper edges require
shared member vertices; narrow intervals can disconnect the sampled cover.
Overlap is a fraction of interval width, not the full scalar range.

```bash
./build/topology_lab --shape twin-peaks --mode contour
```

## Learn HU before real CT

Choose **HU pockets (volume)** in the same **Example** selector as the tori,
or run `./build/topology_lab --hu-example`. No CT files are needed.

Reveal native voxels with `HU <= t`: **24 HU** shows one region, **40 HU** two,
and **60 HU** their joining bridge. **90 HU** reveals the entire synthetic domain.
The computed merge tree, volume and CT-like slice share the sweep. Click a tree
node to inspect its event and voxel region; **Real CT organs** continues to CT.
These are illustrative intensities, not tissue labels. `--hu-threshold` sets
the starting threshold (19–90) for reproducible renders.

## CT organs

For the local LiST case 8, load its uncompressed CT and segmentation with:

```bash
./build/topology_lab --ct --ct-dir dataset/LiST --organ 1 --field hu --medical-mode mapper
```

All medical modes analyze and render a **rectangular organ box**, with a
configurable 20 mm margin by default. Every sample inside the box participates,
including surrounding tissues and unlabeled voxels. The segmentation only locates
the box; the graph is no longer restricted to liver or tumor masks.

LiST label 1 is liver and label 2 is tumor; either selection in **ROI organ** or
`--organ` encloses both labels by default. Use `--roi-selected-label` for a local
tumor box, or disable **Include liver + tumor**. Other datasets
use the selected organ label. **Region: Custom box** accepts original CT bounds for
a particular lesion; the box still includes surrounding samples, not just its mask.

```bash
prime-run ./build/topology_lab --ct --ct-dir dataset/LiST --organ 1 \
  --medical-mode mapper --roi-margin-mm 20
```

In every medical mode, **Domain / ROI...** changes the margin or enables **Full CT
(expensive)**. Trilinear mode starts with the native CT preview: press **Preview
domain** to inspect a box, then **Compute tree** when ready. The volume and slices
remain interactive during computation and after cancellation. Other modes use
**Apply domain** to rebuild. `--full-ct` restores full-image
analysis from the command line. The header reports the analyzed box dimensions;
hover over it for the offset in original CT indices. Cropping preserves HU, sample spacing and
patient coordinates, but changes the analysis domain and potentially its tree.
Margins are clipped to the CT boundary and are not clinical safety margins.
The full CT remains in RAM for organ switching; only the chosen box is analyzed
and uploaded. Interactive box drawing over a full-CT preview is not implemented.

All medical algorithms reuse [persistent topology caches](docs/medical-topology-cache.md).
Inspect cache status or force a rebuild under **Domain / ROI... → Cache**.
Start from a CT seed or box with [Regions together](docs/medical-region-selection.md)
(Spanish), or keep **One element** for individual nodes/branches. Joint selections
support add/remove, contour descendants, undo and focus/context without smoothing.
For the remaining thesis experiment tasks, see the
[pilot checklist](docs/thesis-pilot-tasks.md) (Spanish).

**ANALYSIS → Analyze...** provides HU/connected-HU comparators, a full 3D
annotation reference, coverage/purity/Dice and CSV/JSON session exports.
Use **Case...** or `--ct-case N` to select another patient.
Follow the [analysis workflow](docs/medical-study-workflow.md) (Spanish) to run
the pilot; measurements do not imply anatomical or clinical validation.
See [local CT exploration](docs/medical-local-exploration.md) for local tumor
domains, preview-only runs and optional continuous branch measures.

Completed trilinear trees are cached automatically in
`<ct-dir>/.cache/trilinear-v1/`. Reopening the same field skips tree construction;
the header shows **Tree: cached** after **Compute tree**. Native branch measures
and GPU resources are rebuilt; continuous bounds are computed only on request.
**Domain / ROI... → Rebuild tree (ignore cache)** forces a fresh tree. The first
run must finish construction; the cache is not a checkpoint for interrupted work.
Caching other algorithms remains pending; shared rectangular cropping is available
in Mapper, merge/split, Reeb preview, PL and trilinear modes.

For CT-ORG, place matching `volume-8.nii.gz` and `labels-8.nii.gz` in `ct-org/`,
or use `--ct-dir`. CT-ORG labels include liver (1), bladder (2), lungs (3),
kidneys (4), and bone (5).

```bash
./build/topology_lab --ct --organ 1 --field hu --medical-mode mapper
./build/topology_lab --ct --organ 2 --field height --medical-mode contour
```

Select **HU** or **Superior height (mm)**; height uses patient Z from the NIfTI
affine. Window/level and opacity affect rendering only. Apply cover changes
with **Recompute**.

| Method | Domain and meaning |
|---|---|
| Mapper | Overlapping intervals on native 6-neighbor voxels; shared-voxel edges |
| Merge / split | Discrete sublevel / superlevel component forests; simultaneous equal values |
| Reeb preview | Finite-band adjacency approximation, not exact Reeb extraction |
| Contour tree (PL) | Continuous tetrahedral interpolant on the filled rectangular box |
| Contour tree (trilinear) | Native trilinear field on rectangular organ ROI, or explicit full CT |

Contour interpolation retains voxel-center samples, averages HU at shared cube
corners, and evaluates height in physical coordinates. It can differ from the
6-neighbor graph. The library still supports explicit organ masks and rejects
masked domains with tunnels; the viewer's filled rectangular box avoids those
mask-induced domain holes. See [architecture](docs/architecture.md) for details.

**Display min. voxels** hides nodes and incident edges without changing the
computed graph or statistics. Hidden nodes and sparse Mapper overlap can make
the drawing disconnected. Graph cycles are not anatomical-handle estimates.
The filter defaults to 32 voxels for drawing performance; set it to zero to show the full graph. See the [algorithm audit](docs/topology-algorithm-audit.md)
for independent checks on LiST, Mapper sensitivity and the missing exact Reeb extractor.

## Controls

| Action | Input |
|---|---|
| Pan / zoom the default 2D graph | Drag / scroll; zoom follows the cursor |
| Orbit / zoom the surface, DVR, or optional 3D graph | Drag / scroll |
| Select linked region | Click a Mapper or CT graph node |
| Attenuate context / isolate selection | **ANALYSIS → Selection... → Selection view** |
| Browse CT slices | Scroll over the native slice |
| Center selected region / reset graph view | **Focus ROI** / **Reset view** |
| Explore graph depth | Enable **3D graph** |
| Play / reset surface sweep | Space / R, unless a widget captures input |
| Close | Escape |

Graph depth and horizontal position are layout coordinates, not anatomy.
The 2D layout separates subtree lanes and retains full-graph positions when
filtering; dense networks may still overlap. Vertical ticks show HU or mm.
The CT slice follows native index axes, not anatomical MPR or a radiological
left/right convention. Selected regions are algorithm memberships, not lesions.

Selected regions default to **Focus + context**: nonselected volume samples use
an extinction factor of 0.15 and optional desaturation. **Normal** restores full
context; **Isolate region** hides it, including liver context. **Clear ROI** restores
the unselected view. These controls affect the DVR, not the native CT slice or data.

## Verify

```bash
ctest --test-dir build --output-on-failure
./build/topology_lab --smoke-test
./build/medical_tests ct-org
./build/contour_tests ct-org 2
```

Rendering requires a display and driver, even for hidden windows. For CPU-only
tests, configure with `-DTOPOLOGY_BUILD_VIEWER=OFF`. Use `--frames N` and
`--screenshot output.ppm` for reproducible renders; `--help` lists CLI options.

### GPU tests on Intel/NVIDIA laptops

Enable the real rendering tests explicitly:

```bash
cmake -S . -B build -DTOPOLOGY_TEST_GPU=ON
cmake --build build -j 4
```

Check `glxinfo -B` for the active renderer. On PRIME systems, select NVIDIA for
the test process and its child viewers, without changing the desktop default:

```bash
env __NV_PRIME_RENDER_OFFLOAD=1 __GLX_VENDOR_LIBRARY_NAME=nvidia \
  glxinfo -B
env __NV_PRIME_RENDER_OFFLOAD=1 __GLX_VENDOR_LIBRARY_NAME=nvidia \
  ctest --test-dir build --output-on-failure \
  -R '^(region_rendering|hybrid_rendering|transfer_rendering|trilinear_viewer_smoke)$'
```

On Intel RPL-P with Mesa 26.2.2, rendering tests timed out after 120 seconds;
a debugger located the delay in `glLinkProgram` / Mesa's NIR optimizer,
before any GPU query.
The pre-refactor shader and linker path reproduce the delay; it is not a
uniform-cache regression. The four rendering tests pass on the RTX 4060.
This validates NVIDIA execution, **not** resolution of the Intel/Mesa delay.
Keep the rendering assertions and timeouts; investigate the active driver
instead of treating a timeout as a passing test.

Supports CT-ORG NIfTI case 0, not DICOM or exact general Reeb extraction.
Loading scales both CT and labels and rejects misaligned dimensions/affines.
Memory use scales with the organ crop; this is not an out-of-core pipeline.

[Topology-controlled rendering status](docs/topology-controlled-rendering.md)
documents PL branch rendering, local/inherited transfer functions, linked picking
and the remaining Weber research scope. **ANALYSIS → Selection... → Reveal selected region**
reduces foreground occlusion without moving anatomy; **DVR quality...** provides
an anatomical soft-tissue preset with smooth lighting normals, optional local
shadows and approximate ambient occlusion. This is a research prototype, not validated
for diagnosis or surgical planning.

Dataset: [CT-ORG, Rister et al.](https://doi.org/10.7937/tcia.2019.tt7f4v7o).
DVR design adapted from the sibling `topology-medical-image` project;
[medical volume-rendering background](https://pmc.ncbi.nlm.nih.gov/articles/PMC3138940/).
