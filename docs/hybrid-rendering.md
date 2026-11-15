# Hybrid mesh–volume rendering

The medical viewer can compose transparent dataset surfaces with CT volume
rendering, using per-pixel linked lists (PPLL) and the existing global or
topology-local transfer functions. This is a native C++/OpenGL implementation
of the core composition approach described by Palma et al. (2025), not a Unity
integration or a claim to reproduce the paper's complete application.

## Use it

1. Open a CT dataset in the medical viewer.
2. Open **Hybrid…** and enable **Enable hybrid mesh + DVR**.
3. Adjust **Mesh opacity**, label visibility and mesh colors.
4. Use **Volume contribution** and **Mesh contribution** to compare volume,
   surface and hybrid views. These switches apply when hybrid rendering is enabled.
5. Keep using the existing transfer-function and branch controls for the volume.
   Disable **Guides… → Volume** when comparing unmodified DVR against meshes.

The first activation generates meshes for the loaded CT crop. Generation is
currently synchronous and can pause the UI. Mesh colors and label visibility
are shared with dataset guides; enabling the guide itself is not required.
CT slices, classification, branch picking and visibility queries remain
volume-only. A mesh is not a selectable branch and does not change ownership.

Hybrid rendering requires OpenGL 4.3. The viewer first requests that context;
if unavailable, it falls back to OpenGL 3.3 with standard DVR/topology intact
and the hybrid toggle disabled. The PPLL resolve program is compiled lazily;
standard rendering and queries use a separate GLSL 330 program without PPLL
storage or sorting arrays.

To locate graph nodes from a visible tumor guide, see
[guided CT slice selection](guided-slice-selection.md) (**Ctrl + left-click**).

## Composition pipeline

| Stage | Implementation |
|---|---|
| Surface generation | `labelSurface()` emits outward-facing voxel-cell boundary triangles, removes same-label internal faces, and preserves interfaces between different labels. |
| Registration | Vertices use cropped voxel coordinates, including half-voxel boundaries. The volume's voxel-to-scene transform registers meshes and CT without resampling. |
| Geometry capture | Rasterize both sides without depth rejection. Atomic allocation and head-pointer exchange build one fragment list per viewport pixel. |
| Resolve | Traverse each list and sort by reconstructed ray distance. Equal-depth fragments use label order as a deterministic tie-breaker. |
| Mesh–DVR integration | Front-to-back ray traversal splits volume intervals at surface crossings, including multiple crossings inside one original step. Both contributions share the same accumulator. |

Surface colors have ordinary alpha. Volume materials retain extinction per
millimetre, converted to sample alpha by `1 - exp(-extinction * opacity * length)`.
The accumulator uses `C += (1-A) * color * alpha` and
`A += (1-A) * alpha`. Linear-light mode converts both material sources before
composition and converts the final image back to display color.

The implementation uses the front-to-back alternative permitted by the paper.
The usual volume termination threshold remains 0.995 accumulated opacity.
Surfaces in front of or behind the CT bounds, and surfaces on rays that miss
the CT entirely, still contribute. Changing the volume's global/local transfer
assignment does not change the surface capture/composition procedure.

## Explicit limits and diagnostics

- **Node pool:** 128 MiB by default, configurable in the popup, capped by the
  driver's maximum SSBO block size. Each fragment consumes 32 bytes; head
  pointers additionally consume 4 bytes per viewport pixel. Geometry, CT and
  transfer-function storage are additional allocations.
- **Per-pixel list:** at most 128 surface fragments. Longer lists mark that
  pixel magenta and increment the long-list counter; they are not rendered as
  an apparently valid truncated result.
- **Pool exhaustion:** marks the hybrid viewport magenta. Increase the pool,
  reduce viewport size, or hide surfaces. Increasing the pool does not change
  the per-pixel list limit.
- **Statistics:** **Read GPU statistics** fetches the last rendered hybrid
  frame's fragment, pool-overflow and long-list counters. It synchronizes with
  the GPU only when requested, not on every UI frame.
- **Geometry:** automatic extraction stops explicitly above six million
  vertices. Use a smaller analysis crop if that budget is exceeded. Allocation
  or extraction failures disable hybrid rendering and retain standard DVR;
  the popup shows the error.

Generated meshes are voxel-boundary surfaces, **not smoothed anatomical
reconstructions**. Crop boundaries close their geometry. Interfaces between
different labels retain both surfaces, with deterministic ordering for
coincident fragments. PPLL capture/resolve use pixel-frequency rasterization,
not multisample transparency; the previous MSAA enable state is restored after
the hybrid draw. No claim of clinical accuracy or measured interactive
performance on full CT datasets is made here.

For other registered triangle geometry, `VolumeRenderer::hybridSurfaces()`
accepts `LabelSurfaceVertex` triangles in the current cropped voxel frame with
material labels 1–6. Uploading a new CT or segmentation invalidates these
surfaces. File import and arbitrary per-mesh materials are not included.

## Verification

```sh
cmake -S . -B build -DTOPOLOGY_TEST_GPU=ON
cmake --build build -j 4
ctest --test-dir build --output-on-failure
```

GPU tests require a display. On hybrid NVIDIA systems, select the discrete GPU
when running the tests or viewer, for example:

```sh
env __NV_PRIME_RENDER_OFFLOAD=1 __GLX_VENDOR_LIBRARY_NAME=nvidia \
  ./build/topology_lab --ct --medical-mode trilinear
```

`label_surface_invariants` checks winding, registration, internal-face removal
and rejected inputs. `hybrid_rendering` checks analytical mesh/DVR composition,
draw-order independence, intersecting and closely spaced surfaces, viewport
offsets/resizing, external geometry, global/local PL and native trilinear
materials, unchanged slices/picking, and explicit overflow recovery.
`trilinear_viewer_smoke` exercises the real hybrid popup, its bounds and toggle
through ImGui alongside the existing medical-view workflows.

For the thesis comparison, use identical CT, meshes, cameras, lighting and
sampling settings, changing only global versus local volume appearance.
Benchmark complete GPU frame work separately; these correctness tests do not
establish the performance figures or perceptual benefits reported by the paper.

Verified in this implementation session: 35 CPU tests passed; the three GPU/UI
tests passed on an NVIDIA RTX 4060 Laptop GPU. A forced OpenGL 3.3 Mesa/GLX
run passed the 40-frame teaching-viewer smoke test after context fallback.
The complete medical rendering suite under that forced legacy configuration
was not verified. Full-dataset performance and clinical/perceptual evaluation
remain separate work.

## Review and rollback boundaries

The uncommitted implementation has three review units: surface extraction
with CPU tests; PPLL/DVR composition with GPU tests and capability fallback;
medical UI with its runtime test and this guide. No commits or PRs were created.
Removing the hybrid integration requires removing its CMake sources/tests,
`LabelSurface`, `HybridSurfaceRenderer`, the conditional PPLL path in
`volume.frag`, its `VolumeRenderer`/`Shader` hooks, the context request/fallback
and the medical hybrid controls. The contour algorithms and source datasets
are independent and need no rollback. Preserve unrelated existing changes.

## Reference

Palma, B., Casanova-Salas, P., Gimeno, J., and Casas-Yrurzum, S. (2025).
*Hybrid visualisation of medical image: Surface and volume rendering*.
Computers & Graphics 133, 104453.
https://doi.org/10.1016/j.cag.2025.104453

The external `HybridMedRenderer/` reference remains locally excluded from Git;
none of its source files are required by this implementation.
