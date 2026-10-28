# Full-CT trilinear topology: model and delivery boundaries

The target is Weber et al.'s trilinear topology on the complete CT box, with organ
labels retained as annotations, not used to cut the analysis domain. The existing
**Contour tree (PL)** viewer remains unchanged. The new CPU field is a foundation,
**not yet a trilinear contour tree or a new viewer mode**.

## Scalar-field contract

`TrilinearField` borrows an immutable `MedicalVolume`, without copying/resampling
HU or labels. Original sample centers are integer grid vertices. The domain is
`[0,nx-1] × [0,ny-1] × [0,nz-1]`; it contains `(nx-1)(ny-1)(nz-1)` hexahedra.
There is no half-voxel padding or inferred exterior tissue. Each dimension must
have at least two samples. `vertexIndex` retains original CT linear indices.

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
2. **Partial:** face/body events, shared-face identity and a candidate local
   connectivity graph are implemented. General connectivity certification and
   unresolved degeneracies remain a gate before global tree construction.
3. Build the full tree and vertex/region map, then the branch hierarchy. Keep
   symbolic tie handling distinct from intentional feature simplification.
4. Add measured branch volume/priority and linked selection. Persistence is scalar
   amplitude, not spatial size; report whether measures include descendants and
   whether continuous volume is estimated. Preserve small features on demand.
5. Integrate GPU lookup using the same field and verify CPU/GPU agreement before
   exposing the new mode. Scalar cancellation tubes remain a separate feature.

A critical node is not an anatomical volume. A small selected region may be real,
noise, a selection-scale issue, or optical occlusion. Changing interpolants is not
evidence that any particular historic selection is fixed.

## Local face events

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

## Interior events and numerical limits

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

## Candidate local graph and acceptance gate

`trilinearConnectivity` now supplies a separate exact per-level local reference,
including critical continua; see its [contract and argument](trilinear-connectivity-proof.md).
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
check, not an exact topology oracle. Near-critical behavior and completeness still
need stronger independent validation before this candidate becomes authoritative.

On the native `512×512×75` CT, a non-exhaustive stride-4093 audit sampled 4,721
cells: 4,703 solver-resolved, 4 degenerate and 14 uncertain. These are solver
statuses, **not 4,703 certified topology matches**. Example unresolved corner
values, in `x+2y+4z` order, are retained as dataset-independent regressions:

- `(310,496,0)`: `[-999,-999,-1003,-998,-995,-1000,-995,-1000]`;
- `(495,281,1)`: `[-90,-88,-95,-89,-89,-93,-81,-93]`.

An unresolved cell returns no vertices or edges; global assembly must reject it,
not interpret it as an empty domain. **Stage 2 is not complete:** a justified
degeneracy/exact-predicate policy and stronger connectivity validation are still
required. Native HU remain unchanged, and the viewer is still PL.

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
No viewer behavior changes in this stage; the real-data harness exercises the
field directly. Memory for the complete tree must be measured before integration.

Basis: Weber et al., *Topology-controlled Volume Rendering* (2006), Section III
(trilinear cell connectivity and branch hierarchy), Section V / Algorithm 1
(sample lookup), and Section VIII / Figures 7 and 11 (hypervolume priorities).
For construction/connectivity certification, follow their cited Nielson [12],
Carr et al. [18], Pascucci and Cole-McLaughlin [19], and Carr [40]. The guarded
analytical saddle solver above is implemented; scalar simplification is not.
