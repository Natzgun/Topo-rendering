# Certified local kernels; global production construction remains pending

`TrilinearCellKernel` supplies local graph candidates for event-driven assembly.
It does **not** construct the full CT tree or change the existing PL viewer.
Unlike the older guarded diagnostic widget, its interior-stationary filter uses
exact predicates and retains degenerate stationary sets.

## Filter and kernel contract

- Constant cells need only their connected native edge plateau.
- A partial derivative with nonnegative corner differences and at least one
  positive difference is strictly positive in the open cube. The analogous
  negative test also excludes an interior stationary set.
- Integral native values with magnitude at most 65,535 use an exact fixed-width
  filter. Unsupported values and unresolved quadratic degeneracies use the
  arbitrary-precision stationary-set enumerator, not a numerical tolerance.
- Without an interior stationary set, retain native edges and strict bilinear
  face saddles connected to the four face corners.
- Otherwise construct the exact one-cell contour quotient. Preserve corner and
  face-saddle portals and suppress only nonportal monotone degree-two nodes.
  This fallback still uses the bounded reference algorithm and is expensive.

For the fixed-width filter, corner magnitudes are below `2^16`. Linear,
bilinear and trilinear coefficients are bounded respectively by `2^17`, `2^18`
and `2^19`. The shifted product equations have coefficients below `2^37`;
shift endpoints are below `2^20`. Radical-sign comparison products are below
`2^115`, inside signed 128-bit capacity. All preceding integer operations fit
signed 64 bits. Nonfinite values are rejected before any fast path.

## Verification

```bash
cmake --build build-core --target trilinear_kernel_tests
ctest --test-dir build-core -R trilinear_production_cell_kernel --output-on-failure
```

Checks cover stationary-set filtering and sublevel/superlevel corner-component
correspondence for all 6,561 ternary cells, all 256 binary cells, all 256 binary
patterns scaled to ±65,535, 64 wide-range integer fixtures and a noninteger
stationary-continuum fixture. The independent exact band solver supplies the
connectivity oracle at rational event heights and intervening rational levels.
This is differential validation, not a claim that a global production tree has
already been built.

The remaining production work is implicit global adjacency, certified shared-face
assembly, compact join/split sweeps and combination, full-CT ownership storage,
progress/cancellation, and measured memory/time. Interactive trilinear branch
exploration remains unconnected until those results are available.
