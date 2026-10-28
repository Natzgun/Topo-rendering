# Exact local connectivity contract and argument

`trilinearConnectivity` computes components of the **closed** set `f<=t` in one
unit hexahedron; changing the sign computes `f>=t`. Inputs are the exact rational
values represented by finite binary64 samples and threshold. Output labels the
eight corners by the smallest corner in their component, or `-1` if inactive.
This is a local reference method derived from multi-affinity, not a claim that
Weber or Carr used this particular implementation. It requires no Morse/generic
position assumption and never changes a sample or introduces an epsilon.

## 1. Reduce to two bilinear restrictions

Let `A(x,y)=f(x,y,0)-t`, `B(x,y)=f(x,y,1)-t`. Since the interpolant is linear
in `z`, the projection of `f<=t` onto the square is exactly

`D = {A<=0} union {B<=0}`.

Every nonempty projection fiber is a closed interval. Projection is a closed
map from a compact set. Therefore connected components correspond: if a
preimage of a connected component split into two disjoint compact parts, their
projections would be disjoint closed parts covering that component (an interval
fiber cannot meet both), a contradiction. These sets are semialgebraic, so their
connected components are path-connected as well.

Every component contains a cube corner: from any point choose a nonincreasing
axis-parallel segment to an endpoint in each coordinate, successively. Linearity
keeps the path in the sublevel. Thus corner equivalence represents **all** local
components, not merely those seen by a finite sampling lattice.

## 2. Partition the planar problem exactly

At fixed `x`, both bilinear restrictions are linear in `y`. Each feasible fiber
is empty or one closed interval touching `y=0` or `y=1`. Write their endpoint
values as `A0(x), A1(x), B0(x), B1(x)`, all linear polynomials.

A fiber is nonempty iff one of its endpoints is nonpositive. Two such intervals
intersect if they share a feasible endpoint, or if their interior bounds overlap.
In the remaining, oppositely oriented case this is decided by the sign of

`R(x)=A0(x)*B1(x)-B0(x)*A1(x)`.

If A's interval starts at `y=0`, overlap means `R>=0`; otherwise it means `R<=0`.
These inequalities follow by cross-multiplying bounds with their known slope
signs. Equality includes touching intervals, which is essential at critical levels.

Partition `[0,1]` at all roots of the four endpoint polynomials and `R` (degree
at most two). Retain every root as a section plus a rational sample in each open
slab. Identically zero polynomials have constant zero sign, requiring no isolated
root. Repeated roots and coincident roots are retained/deduplicated exactly.

## 3. Recover connectivity without a sampling approximation

All endpoint/resultant signs are invariant within each open slab. Its feasible
interval bounds are continuous there; each nonempty sheet portion is connected.
At an adjacent root section its limit belongs to the corresponding closed feasible
interval. Connect each nonempty sheet to the same sheet on adjacent sections and
connect the two sheets exactly when their intervals overlap on a section/slab.
Each edge is therefore sound. The section/slab decomposition covers the square,
and all possible feasibility/overlap changes occur at the retained roots, making
the incidence graph complete. This also covers plateaus and stationary continua.

Quadratic roots are represented symbolically as `a+b*sqrt(d)` with rational
coefficients. Exact rational signs and sign-aware squaring establish root order,
equality and polynomial signs, including different radicands. No numerical square
root, perturbation, snapping or root-separation tolerance is used. Dyadic bisection
finds a rational strictly between distinct roots, using exact comparisons.

## Boundary of this result

The solver gives **local sublevel/superlevel connectivity at a supplied finite
level**, including at degeneracies. It does not enumerate an algebraically ordered
global critical-event schedule, materialize a full-volume contour tree, recover
genus, or integrate rendering. A separate [bounded reference tree](trilinear-reference-tree.md)
now provides tree construction; scalable CT/GPU integration remains later work. The guarded isolated
saddle detector and candidate graph are diagnostics, not fallback authorities.
This exact implementation prioritizes reference correctness over interactive speed.
