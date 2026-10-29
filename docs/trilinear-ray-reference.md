# Stage 5: exact CPU material and ray reference

`trilinearMaterialSample` and `trilinearRay` begin stage 5 with an independent CPU
oracle for branch-aware optical sampling. The [native GPU integration](trilinear-gpu.md)
now uses the same ownership model and supplies local/inherited TF rendering and
linked selection. Complete-CT preprocessing and full-system acceptance remain
separate gates.

## Verify

```bash
cmake --build build-core --target trilinear_ray_tests
ctest --test-dir build-core --output-on-failure -R '^trilinear_ray_reference$'
./build-core/trilinear_production --ray-reference
```

The CLI constructs the analytical two-peak tree and hierarchy, then traces a
central forward ray along native x. `--ct-dir DIR --ray-reference` runs the same
headless reference after constructing the complete dataset, with explicit physical
length, transmittance, sample count and picked representative in the output.

## Contract

| Operation | Behavior |
|-----------|----------|
| Classification | Exact trilinear HU and Algorithm 1 reduced-tree ownership |
| Branch TF | Native owner → visible representative → nearest inherited override, otherwise global TF |
| HU window | Positive finite width; normalization happens only after exact ownership |
| Domain | Native box `[0, dimensions-1]`, not the half-voxel PL/display extension |
| Ray length | Full voxel-to-patient linear transform, including reflection and shear |
| Integration | Configurable phase (midpoint by default), final partial segment, Beer–Lambert extinction in `mm^-1` |
| Picking | First visible representative whose per-segment alpha reaches the configured threshold |
| Budget | Explicit refusal/cancellation; never silently increase the sampling step |
| Query controls | Selected/context extinction, foreground reveal and optional scalar-band visibility |

The result is premultiplied RGB/alpha and transmittance without a background,
shading, focus color tint or display-gamma conversion. Optical lookup is floating point; field
topology and native HU are unchanged. This is a correctness reference, not an
interactive CPU renderer. Tree, exploration and TF objects must belong together
and outlive the call.

Tests cover exact HU, local/inherited TFs, preserving hidden edits under LOD,
transparent misses, physical step invariance for uniform extinction, clipping,
affine distances, sample budgets and cancellation. RGB comparisons tolerate the
existing float TF interpolator's rounding; analytic transmittance is checked
separately in double precision.

## Remaining acceptance

- Validate full-system performance and GPU uncertainty coverage on the actual CT.
- Extend native CPU/GPU agreement beyond the current regular/plateau/boundary and
  degenerate-fallback fixtures; do not label uncertified samples as exact GPU owners.
