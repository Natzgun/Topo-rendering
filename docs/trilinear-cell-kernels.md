# Certified local kernels; global production construction remains pending

`TrilinearCellKernel` supplies local graph candidates for event-driven assembly.
It does **not** construct the full CT tree by itself; global construction uses
`trilinearProductionTree`.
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

### Shared-face assembly acceptance

`trilinear_kernel_gluing_tests` assembles 72 two-cell fixtures across all three
axes, eight seeded eight-cell boxes, and a constant eight-cell plateau.
It identifies shared faces by normal
axis and global lower coordinates. If several native or face portals map to one
local quotient node, equal-height edges preserve all global portal identities.
No portal is dropped because it aliases another local node.

For every rational event height and intervening rational separator, the assembled
graph's closed sublevel/superlevel components must be in bijection with the
independent exact global band components. This compares ownership, not only
component counts, and checks that no continuous component lacks a native anchor.
This small explicit assembly is test-only; it is not the proposed CT memory layout.

`TrilinearImplicitGraph` now assembles these connections over the complete native
field. Native six-neighbor edges are implicit; rolling face-ID frontiers retain
shared-face identity without a whole-volume dictionary. Additional links and
event values have explicit container budgets and cancellable cell progress.
The gluing acceptance test now also checks this implicit representation against
the independent exact global components. This assembly prerequisite alone does
not establish full-CT tree construction time, memory or interactive acceptance.

## Native CT audit, not tree construction

```bash
cmake --build build-core --target trilinear_cell_audit
/usr/bin/time -v ./build-core/trilinear_cell_audit ct-org 1
```

The final argument is a cell stride; `1` checks every cell, whereas the default
`4093` is only a sampling audit. The tool prints the distinction explicitly and
compiles at most 16 interior kernels to bound the diagnostic cost. It never
assembles a global graph or computes a contour tree.

On the current native `512×512×541` volume, the exhaustive scan checked
**141,005,340 cells**, finding **6,275,967** with interior stationary sets.
The measured filter/audit loop took 5.83642 seconds, including 0.0724237 seconds
for 16 exact local kernel compilations. Wall time including volume loading was
7.06 seconds and peak resident memory was 1,389,556 KiB on this machine.
These timings and memory are **not** full-tree construction measurements.
The large number of interior cells makes the uncached one-cell reference
fallback an unresolved production bottleneck; extrapolating 16 compilations
does not establish the runtime of a future global constructor.
