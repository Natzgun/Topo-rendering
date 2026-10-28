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
no mask crop or level subsampling occurs.

## Augmented contour tree

`trilinearContourComplex` now constructs an augmented contour tree. Exact rational
cuts separate consecutive candidate heights. Each closed band contains exactly
one distinct candidate height; its connected components represent the level
components at that height, including regular crossings. Components on intervening
cuts are arcs with verified incidence to exactly one component in each neighboring
band. A regular band contains no additional stationary value, so it is a contour
product until its sole event height; a second unrecorded merge/split cannot hide
inside it. Simultaneous but disconnected events remain separate band components.

The rectangular domain is contractible, hence its Reeb quotient is a tree.
Construction checks connected-tree incidence and never cuts a cycle to force a
result. Exact heights and native vertex-to-augmented-node correspondence are
retained. Tests cover constants, planes, two disconnected maxima at one height,
irrational body saddles, native HU ownership and cut/arc counts.

The reference performs `(2*K-1)*numberOfCells` cell visits for K height batches,
in addition to event scheduling. Visit/node/occurrence/table budgets fail
explicitly. Peak assembly holds up to three dense edge tables plus exact scratch
and result storage. This is **not a scalable full-CT algorithm yet** and is not
wired into the viewer.

`trilinearContourTree` independently sweeps the incidence graph in both exact
height orders, combines augmented join/split trees by leaf pruning, and requires
the result to reproduce the band incidence edge-for-edge. It suppresses only
monotone degree-two nodes. Native vertex and augmented node/arc ownership are
propagated to the reduced node/open-arc partition. Equal-height provenance order
never changes field values or introduces an output zero-height edge.
All 256 binary one-cell fields exercise construction, join/split combination and
reduction, in addition to analytical irrational/tied/multi-cell fixtures.
Additional regular levels, different from construction cuts, are checked against
the independent local isosurface solver on that corpus and eight seeded fields.
`trilinearTreeSample` evaluates the tensor interpolant exactly at binary64 index
coordinates, then locates the point through a global rational band. At an event
height it uses that event band; otherwise a band to the intervening regular cut
contains no critical height and identifies exactly one arc. Equal-valued points
on disconnected contours remain separate. Out-of-domain positions stay outside;
there is no half-voxel padding. The source must remain unchanged after building
the tree. Lookup deliberately costs a complete band query and is **not** suitable
for per-ray samples. The [branch exploration layer](trilinear-branch-exploration.md)
now supplies a hierarchy, explicit native-support metrics, display grouping,
parent selection and inherited TF compatibility without scalar simplification.

## End-to-end reference harness

Run `./build/trilinear_reference --criterion volume --threshold 9 --select 0`.
The default two-peak fixture reports three contour nodes, two arcs and two
branches, with exact continuous branch volumes. `--max-boxes 0` reports unresolved
bounds and retains the potentially significant child. The CPU reference works
without an OpenGL viewer build. Small NIfTI inputs may use `--ct-dir DIR`; the
current loader's file/label contract applies. Reference work budgets are not
automatically relaxed for large CTs.

Acceptance includes Clang ASan/UBSan runs of the tree corpus, exploration,
continuous measures and both CLI smoke cases (five tests, no sanitizer findings).
