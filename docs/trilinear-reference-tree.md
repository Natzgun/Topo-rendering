# Exact reference contour tree and exploration boundaries

The reference construction uses exact rational **bands** around ordered event
heights. It avoids rounding irrational saddles into binary64 thresholds. This is
a correctness-oriented route, not a claim to reproduce Weber's cell widget or
to provide interactive full-CT preprocessing.

## Band connectivity argument

For a closed band `l<=f<=h`, projection along z has connected interval fibers.
Writing `A=f(x,y,0)` and `B=f(x,y,1)`, its projection is
`{A<=h,B>=l} union {B<=h,A>=l}`. Each piece, at fixed x, is an intersection
of linear-inequality intervals in y. The pieces overlap exactly when all four
inequalities have a common feasible y. For closed intervals in one dimension,
pairwise intersection is equivalent to a common intersection.

An exact section/slab decomposition at all endpoint zeros and pairwise quadratic
determinant roots therefore recovers both pieces and their incidence. This is
the same closed-fiber/section argument used by the local level-set oracle.
Every band component contains a level component, which reaches a cube edge;
every feasible part of one edge is an interval. These are complete anchors,
including plateaus and critical touching, not a finite spatial sampling lattice.

`trilinearBandConnectivity` labels canonical local edges and optionally locates
an exact binary64-coordinate point in its component. Rational bounds and exact
separators between radical heights remove the need to evaluate a rounded
approximation of an irrational event. Tests compare zero-width bands against
the independent level-set implementation on all 6,561 ternary cells, exercise
nonzero rational bands in three projections, and check point ownership.

## Delivery status

Local band predicates and global rational-band component assembly are implemented.
`trilinearBandComponents` uses the same canonical native grid edges and explicit
edge-table budget as the global level oracle. Boundary/plateau touching is retained;
no mask crop or level subsampling occurs. Contour-tree assembly, continuous
correspondence and branch metrics are subsequent work.
