# Exact isosurface components for contour-tree validation

The stage-3 reference oracle computes connected components of `f=t` itself,
not just of `f<=t` or `f>=t`. This provides an independent acceptance boundary
for the future contour tree: counting branches in a join tree alone is not an
isosurface-component test. No tree or rendering mode is introduced by this API.

## Local contract

`trilinearLevelConnectivity(cell,t,axis)` labels the twelve cube edges by the
smallest edge in their level component, or `-1` if they miss the level. Inputs
are exact finite binary64 values. Entire level edges, faces and constant cells
are retained as connected sets; touching at a critical point counts as connected.
The projection axis affects computation but not the mathematical result.

For projection along `z`, write `A=f(x,y,0)-t`, `B=f(x,y,1)-t`. The level set
projects onto `{A<=0,B>=0} union {A>=0,B<=0}`. A projection fiber is a single
point unless `A=B=0`, when it is the entire vertical interval. It is always
connected and compact, so the closed-map component argument in the
[sublevel proof](trilinear-connectivity-proof.md) applies unchanged.

At fixed `x`, each oriented piece is the intersection of two linear-inequality
intervals in `y`. Use exactly the same endpoint roots and quadratic resultant
as the sublevel solver. Each feasible oriented section/slab is connected; join
adjacent pieces of the same orientation. The two orientations intersect iff the
two sheet linears have a common zero in `[0,1]`: their determinant vanishes and
each linear straddles zero (including zero endpoints/identically zero linears).
These are exact rational/quadratic predicates, not numerical root tests.

Every level component meets an edge. Intersect through any point with an
axis-aligned slice: its bilinear level component reaches the slice boundary
(bilinear contours are hyperbola arcs, lines or the entire square, never an
interior closed contour or isolated interior point). The reached cube face has
the same bilinear property and leads to an edge. Each intersected cube edge is
a point or entire interval, hence one connected anchor. The implementation
checks that every computed component has an edge anchor rather than silently
discarding unrepresented components.

## Verification and limits

`trilinearLevelComponents(field,t,maxEdgeTableBytes)` assembles the complete
rectangular grid, gluing local edge anchors by native grid-edge IDs. Shared-face
bilinear contours always reach face edges, so every cross-cell connection has a
shared anchor (including whole level faces/edges and vertex-only touching).
The returned dense table labels each intersected native grid edge by the smallest
edge in its global component. Labels never restrict the domain. This correspondence
is for level-edge anchors, **not yet arbitrary positions or contour arcs**.

The output/union table costs `sizeof(size_t)*numberOfGridEdges` bytes. A default
256 MiB table budget is checked before allocation; temporary exact arithmetic is
additional. Cells outside the corner range are skipped exactly; constant level
cells need no rational solver. All other intersected cells use the exact local
query. This is a CPU reference, not a full-CT preprocessing performance claim.
The function reports visited and exact-solved cells and never silently crops or
subsamples to meet its budget.

Run `ctest --test-dir build -R trilinear_level --output-on-failure`.
Analytical fixtures cover planes, two hyperbola sheets, four product sheets,
critical cone touching, stationary continua, subnormal offsets and plateaus.
All 6,561 ternary corner configurations at level zero are checked in three
projection directions. Agreement is a regression check, not the proof above.
Global tests additionally cover shared-face planes, four disjoint sheets,
critical intersections, disconnected bubbles, native vertex extrema, label
independence, canonical native edge IDs and explicit memory-budget rejection.

This finite-level oracle does **not** enumerate critical events, construct or
combine join/split trees, assign arbitrary CT positions to contour arcs, or
build the branch hierarchy. Those operations are now provided separately by the
[bounded CPU reference](trilinear-reference-tree.md), not by this finite-level API.
