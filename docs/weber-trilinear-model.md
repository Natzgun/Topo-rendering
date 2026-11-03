# Full-CT trilinear topology: model and delivery boundaries

The target is Weber et al.'s trilinear topology on a rectangular CT box, with organ
labels retained as annotations, not used as holes or exclusions inside that box.
The viewer now defaults to a selected-organ bounding box with 20 mm margin;
`--full-ct` retains complete-image analysis. Headless construction still uses the
full CT. Cropping changes the domain, not the interpolant or retained HU. The existing
**Contour tree (PL)** viewer remains unchanged. An exact CPU reference now builds
trilinear trees and branch measures on bounded inputs. An
[event-driven constructor and native trilinear branch UI](trilinear-production-tree.md)
are now implemented; **full `volume-8` acceptance is still pending**. The
[native GPU rendering path](trilinear-gpu.md) applies branch TFs and links selection,
with explicit unresolved-sample diagnostics, not guessed topology.

## Scalar-field contract

`TrilinearField` borrows an immutable `MedicalVolume`, without copying/resampling
HU or labels. Original sample centers are integer grid vertices. The domain is
`[0,nx-1] × [0,ny-1] × [0,nz-1]`; it contains `(nx-1)(ny-1)(nz-1)` hexahedra.
There is no half-voxel padding or inferred exterior tissue. Each dimension must
have at least two samples. `vertexIndex` addresses the analyzed grid; for a crop,
add the box offset to its 3D indices to recover original CT indices. Its translated
affine preserves physical patient coordinates.

In a unit cell, with `B0(t)=1-t` and `B1(t)=t`, the field is
`f(x,y,z) = sum(v_ijk Bi(x) Bj(y) Bk(z))`. Corners are ordered `i+2j+4k`.
Adjacent cells share a bilinear face. Derivatives are in index/cell coordinates,
not patient-space gradients; use the inverse transpose of the affine's linear
part for physical gradients. Outside/nonfinite queries return no sample.

`TrilinearCell::bracket` implements Section V, Algorithm 1: choose ascending and
descending axis-parallel paths through the sample and continue them to vertices.
These are not necessarily the cell's global extrema. They will support lookup
in a future branch hierarchy; they do **not** replace critical-point detection.

## Independently reviewable stages

1. **Implemented:** native full-CT field, analytical derivatives and Algorithm 1
   endpoints, with analytical polynomial, face/body saddle and native-data tests.
2. **Implemented:** local closed sublevel/superlevel connectivity, including
   degenerate critical sets and shared faces, with exact predicates. The guarded
   saddle detectors/candidate graph are diagnostics, not the topology authority.
3. **CPU reference implemented:** exact event schedule, rational-band incidence,
   join/split construction and combination, regular-node suppression, native and
   continuous position/region correspondence, and branch hierarchy. See the
   [reference construction](trilinear-reference-tree.md). The reference makes
   complete-grid passes per height. The separate implicit-graph constructor now
   avoids those passes and supplies native ownership and Algorithm 1 lookup;
   full-CT construction/acceptance remains in progress.
4. **CPU exploration implemented:** HU persistence, explicit native-support
   estimates, [continuous volume/hypervolume bounds](trilinear-continuous-measures.md),
   criterion-based detail, parent selection and inherited TF compatibility.
   Uncertain branches are preserved by continuous-bound filtering. The interactive
   branch UI now supports criteria, detail levels, parent selection and inherited
    local TF editing in a separate trilinear mode; full-CT UI acceptance is pending.
5. **Implemented with acceptance limits:** native tensor GPU sampling, branch TFs,
   linked selection and exact CPU query fallback. Fixture CPU/GPU tests pass;
   uncertified GPU ownership remains explicit. Full-CT memory, frame/query time
   and uncertainty coverage must be measured before full-system acceptance.
   Scalar cancellation tubes remain a separate feature.

A critical node is not an anatomical volume. A small selected region may be real,
noise, a selection-scale issue, or optical occlusion. Changing interpolants is not
evidence that any particular historic selection is fixed.

Run `./build/trilinear_reference --criterion volume --threshold 9 --select 0`
for a bounded two-peak example. It prints exact continuous measure intervals and
selection parents. `--max-boxes 0` demonstrates conservative unresolved bounds.
`--ct-dir DIR` uses the current medical loader without organ cropping, but large
inputs are deliberately refused by reference budgets, not silently downsampled.

The [local assembly kernels](trilinear-cell-kernels.md) now have exact-filter and
shared-face differential tests. An exhaustive stationary-set audit of the current
`512×512×541` CT checks all 141,005,340 cells, but constructs **no global tree**.
The interior-kernel fallback remains expensive. Global assembly and branch UI are
now implemented separately; this audit alone does not complete stages 3 or 4.

## Diagnostic face events

A face restricts the field to `a+b*u+c*v+d*u*v`. When `d != 0`, the only
possible interior stationary point is `(u,v)=(-c/d,-b/d)`; its Hessian has
eigenvalues of opposite sign. Only points strictly inside the face are retained.
Affine and constant faces need no isolated saddle. Face identity is the global
lower grid vertex plus normal axis, independent of which incident cell visits it.
The same face's coefficients use the same four samples in the same order.

`trilinearFaceSaddle` uses long-double arithmetic for the predicate and reports
`Uncertain` for an interior candidate within `1e-12` of an edge, rather than
snapping it. This is a floating-point guard, not an exact-arithmetic certificate.
The API reports face events only; these alone are not complete cell topology.

## Diagnostic interior events and numerical limits

Write `f=a+b*x+c*y+d*z+e*x*y+f*x*z+g*y*z+h*x*y*z`. With `U=e+h*z`, the first
two gradient equations give `x=-(c+g*z)/U`, `y=-(b+f*z)/U`. The remaining
equation becomes `A*z²+B*z+C=0`, where

- `A=h*(d*h-f*g)`;
- `B=2*e*(d*h-f*g)`;
- `C=d*e²-e*(f*c+g*b)+h*b*c`.

This gives at most two nondegenerate interior saddles. The implementation selects
an axis chart, normalizes the corner range, uses long-double elimination and a
cancellation-resistant quadratic formula, then checks the domain and gradient
residual. A tiny nonzero quadratic term is retained, not rounded into a linear
equation. A derivative with a strict sign inside the cube rules out body events.
For off-diagonal Hessian entries `U,V,W`, `det(H)=2*U*V*W` and `trace(H)=0`;
the determinant sign distinguishes index two (positive) from index one (negative).

Stationary continua, multiple roots and near-singular/near-boundary predicates
return `Degenerate` or `Uncertain`, with **no usable body-event list**. These are
not equivalent to proving that the cell has no saddle. Constant cells are handled
without an isolated event. Guards use `1e-12` in normalized coordinates/scalars;
this is not an exact-predicate implementation. Critical-event detection by itself
does not yet certify sublevel/superlevel connectivity or implement a contour tree.

## Exact authority versus the diagnostic candidate

`trilinearConnectivity` supplies exact per-level local connectivity, including
critical continua; see its [contract and argument](trilinear-connectivity-proof.md).
The guarded candidate below is retained only as a diagnostic. Its rejected cases
do not justify dropping topology or perturbing samples; use the exact query.

`trilinearCellGraph` retains the twelve cube edges, connects each face saddle to
its four corners, and each body saddle to ascending/descending corner endpoints
on the six boundary faces. Edges encode monotone paths, not straight segments:
axis lines through a stationary point are constant, and the remaining face path
uses linear coordinate segments. This derives from multi-affinity and the path
principle in Weber Section V; it is not a claimed reproduction of Carr's widget.
Every shared face event carries a local face number resolvable to the global key.
The graph is local and disposable, not a proposed allocation per CT cell.

These path constructions motivate the candidate graph but do not, by themselves,
prove completeness for every cell: omitting a valid connection can still produce
a wrong tree. The graph is **not wired into global join/split construction**.
Analytical tests check known face/body merge transitions; separate `33³` lattice
tests compare corner connectivity of sublevels and superlevels on analytical and
24 seeded generic fields, away from critical levels. Finite sampling is a sanity
check, not an exact topology oracle. The separate exact method, rather than this
candidate, supplies the local completeness/degeneracy contract.

On the native `512×512×75` CT, a non-exhaustive stride-4093 audit sampled 4,721
cells: 4,703 solver-resolved, 4 degenerate and 14 uncertain. These are solver
statuses, **not 4,703 certified topology matches**. Example unresolved corner
values, in `x+2y+4z` order, are retained as dataset-independent regressions:

- `(310,496,0)`: `[-999,-999,-1003,-998,-995,-1000,-995,-1000]`;
- `(495,281,1)`: `[-90,-88,-95,-89,-89,-93,-81,-93]`.

The candidate still returns no graph for unresolved cells; it must never be used
as an empty-domain fallback. The exact method does not need an isolated saddle
list and handles those same critical sets without perturbation. A second audit
queried all 4,721 sampled cells at a midpoint level in both filtrations and all
three projection directions. The 18 formerly rejected cells were additionally
queried at their corner values, adjacent binary64 levels and intervening levels:
**30,930 exact queries, zero projection disagreements**. This is not an exhaustive
CT audit; correctness does not follow from axis agreement alone.

The acceptance corpus also covers all `3^8=6,561` corner configurations from
`{-1,0,1}` at level zero (both closed filtrations, all three projections), all 48
cube symmetries on eight seeded cells, analytical critical transitions (including
subnormal offsets), and independent lattice checks away from critical values.

**Stage 2 is complete for local connected-component queries at a supplied finite
level**, not for a globally ordered critical-event schedule or a materialized
tree. No global tree was fabricated from the diagnostic graph. Native HU remain
unchanged, and the viewer is still PL. The exact CPU query is a correctness
reference, not an interactive-performance claim.

## Verification and references

Exact local predicates use the header-only Boost.Multiprecision `cpp_rational`
type (`boost/multiprecision/cpp_int.hpp`, required at configure time). Binary64
inputs are converted explicitly to their exact dyadic rational values, including
subnormals. Polynomial roots have the form `a+b*sqrt(d)`. Signs, equality and
ordering use rational arithmetic and sign-aware squaring, not approximate roots
or a numerical epsilon. Tests include different radical representations of the
same number and adjacent/subnormal double inputs. These primitives support the
exact local connectivity implementation; they do not modify native data.

Run `ctest --test-dir build -R trilinear_field --output-on-failure`.
Optional native-data check: `./build/trilinear_field_tests ct-org`.
Local event/graph tests: `ctest --test-dir build -R trilinear --output-on-failure`.
Non-exhaustive cell audit: `./build/trilinear_cell_tests ct-org`.
Exact acceptance corpus and CT audit: `./build/trilinear_connectivity_tests ct-org`.
No viewer behavior changes in this stage; the real-data harness exercises the
field directly. Memory for the complete tree must be measured before integration.

Basis: Weber et al., *Topology-controlled Volume Rendering* (2006), Section III
(trilinear cell connectivity and branch hierarchy), Section V / Algorithm 1
(sample lookup), and Section VIII / Figures 7 and 11 (hypervolume priorities).
For construction/connectivity certification, follow their cited Nielson [12],
Carr et al. [18], Pascucci and Cole-McLaughlin [19], and Carr [40]. The guarded
analytical saddle solver above is implemented; scalar simplification is not.
