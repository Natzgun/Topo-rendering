# Native trilinear branch rendering and linked selection

The native trilinear viewer now applies branch-local/inherited transfer functions
on GPU rays and links tree, slice and volume selection. It does not substitute the
PL interpolant. **Whole-CT construction, GPU memory and full-system performance
remain acceptance gates; small fixtures do not close them.**

## Use

```bash
./build/topology_lab --ct --ct-dir ct-org --medical-mode trilinear
```

The default domain is the selected organ's rectangular box plus 20 mm, retaining
all native samples inside. Use **Domain / ROI...** or `--roi-margin-mm` to adjust
the margin, or `--full-ct` for complete-image analysis. Crop coordinates are local
indices with a translated patient affine; tree lookup and CPU fallback borrow the
same retained cropped field. See [domain details](trilinear-production-tree.md).

- Enable **Native branch rendering** in the branch window.
- Edit a local TF or select **Inherit TF**. Detail grouping preserves hidden edits.
- Select a branch in the tree/list to highlight it in the volume and slice.
- Right-click the volume or slice to select its visible branch in the tree.
- Disable native branch rendering to retain the original global-TF DVR.

## Classification without guessed IDs

The GPU fetches the eight unchanged native HU, evaluates the tensor interpolant
and its analytical gradient, follows Algorithm 1 endpoints, then walks the same
rooted reduced-tree path as the [exact CPU reference](trilinear-ray-reference.md).
Physical gradients use the inverse-transpose affine. Native rays clip to sample
bounds `[0, dimensions-1]`, not the PL half-voxel extension.

Binary32 outward intervals decide endpoint ordering and whether a sample lies
strictly inside a contour arc. Critical node heights have float enclosures
**certified by exact CPU comparisons**, not rounded display values. Native vertices
and constant plateaus use their existing exact native owners. Independent-axis
ties are recognized without perturbing HU.

| GPU result | Meaning |
|------------|---------|
| Nonnegative branch | Ownership certified by these predicates |
| `-1` | Outside the native domain |
| `-2` | Arithmetic cannot certify ownership, or a native ray exceeds its step budget |
| Internal `-3` | Ownership was not needed: all effective TF tables coincide and no query/focus requests an ID |

`-3` never identifies a branch. It permits common-material rendering without
performing unnecessary ownership predicates. Queries still classify explicitly.

Uncertified samples render **magenta**, not a guessed branch, an invisible hole,
or a PL fallback. Point, pick and focus-visibility queries retry uncertain results
with the exact CPU reference. Secondary lighting treats unresolved material as
conservatively opaque. Subnormal critical intervals are widened; unsupported
subnormal native HU are refused explicitly. Original CT/HU/labels remain unchanged.

This is not a claim that finite GPU arithmetic can exactly resolve every degenerate
critical sample. A scene with substantial magenta coverage still needs work before
it can be accepted as a complete interactive result.

## Transfer and query agreement

GPU TF records use the native branch's visible representative and nearest inherited
override. Extinction remains in `mm^-1`, with Beer–Lambert segment composition.
The existing foreground/context controls use native materials too. CPU query
fallbacks reproduce the selected/context extinction, foreground reveal, scalar
band and deterministic sample phase rather than using a different global TF.

The GPU refuses rounded node/arc/branch IDs at `2^24`, unavailable texture/buffer
capacity, and native rays requiring more than 4,096 steps. It does not silently
coarsen a native ray. Exact CPU query work has its own explicit sample budget.
Additional native ownership texture storage is 12 bytes per sample, excluding
the original HU/mask/display resources and driver allocation overhead.

## Verification

```bash
ctest --test-dir build --output-on-failure -R '^(transfer_rendering|trilinear_viewer_smoke|trilinear_ray_reference)$'
```

The GPU suite checks 288 regular affine samples, 128 two-peak samples with
disconnected simultaneous maxima, native vertices/boundaries, constant plateaus,
an explicitly unresolved degenerate query with exact fallback, local/inherited
TFs, hidden-edit preservation, slice/volume picking, transparent misses and
physical opacity. The reported regular/two-peak samples were all certified and
agreed with exact CPU ownership. The former PL-specific tests have been removed.

Remaining acceptance: full-CT completion, peak CPU/GPU memory, time to interactive
display, frame/query performance and uncertainty coverage on the actual dataset.
