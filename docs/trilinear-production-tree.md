# Native trilinear tree construction and branch exploration

An event-driven CPU constructor and **Contour tree (trilinear, full CT)** analysis
mode are implemented. They preserve the complete CT domain and native HU.
Full `volume-8` construction is undergoing acceptance; small-fixture success alone
does not close that gate. GPU trilinear classification remains stage 5.

## Run

```bash
./build-core/trilinear_production
./build-core/trilinear_production --ct-dir ct-org
./build/topology_lab --ct --ct-dir ct-org --medical-mode trilinear
```

The headless default is the two-peak example. Real-data commands use the current
loader without organ cropping or resampling. SIGINT cancels headless construction;
the viewer shows worker progress and a Cancel button. The existing PL mode stays
independent.

## Construction and lookup

1. Traverse native cells once. Native grid edges are implicit. Exact face events
   use rolling row/plane ID frontiers, not a full-volume face dictionary.
2. Retain certified face/interior connections from local kernels. Equal-valued
   portal aliases preserve every global native/face identity.
3. Order vertices by native HU or exact radical comparisons. Total ID order handles
   ties temporarily without perturbing HU.
4. Sweep join/split trees with compact parent, child-count and child-XOR arrays.
   Combine by leaf pruning; contract only connected equal-height edges.
5. Suppress only monotone degree-two nodes and propagate native node/open-arc
   ownership. The rectangular full domain must yield a connected tree.

No complete-grid band query is performed for each event height. Interior kernels
still use an exact one-cell quotient fallback; millions of these can make
preprocessing expensive. Small-example timings are not full-CT throughput claims.

`trilinearProductionSample` evaluates the tensor field and Algorithm 1 endpoint
decisions exactly at binary64 index positions. Descending/ascending native
endpoints identify a reduced-tree path; exact heights along that path identify the
query node or arc. It does not recompute a global band table.

The tree borrows an immutable `MedicalVolume`, which must outlive it. The viewer
retains shared ownership. Exact node comparisons, not rounded display ranks,
govern branch pruning. Display positions are never TF inputs or topology predicates.

## Memory, progress and cancellation

`TrilinearBuildOptions` bounds graph-container and sweep-container allocations and
provides progress/cancellation callbacks. These bounds exclude the borrowed CT,
arbitrary-precision heap allocations, display copies and GPU resources: they are
**not** a whole-process RSS guarantee. Budget refusal is explicit, never a reason
to silently crop, quantize or reduce resolution.

## Branch exploration, not field simplification

The branch window supports persistence, native support estimates and conservative
continuous volume/hypervolume bounds, with adjustable detail and Show all branches.
It reports exclusive/descendant-inclusive support, continuous uncertainty, parent
selection, local TF creation and inheritance. Hidden children retain edits.

Support metrics are quadrature estimates on clipped native dual cells. Production
subtree hypervolume uses each ancestor's own attachment through HU-ordered
Euler-subtree/Fenwick sums, not a per-sample ancestor walk. Counting order is used
only for already integral native HU; nonintegral samples are sorted without
quantization. Reporting arithmetic never decides field topology.

Continuous integration retains exact bounds and explicit unresolved volume. Lazy
cell seeding avoids allocating an adaptive box for every native cell. Nonzero
uncertainty is not shown as a completed integral. Continuous-bound detail criteria
preserve potentially significant unresolved branches.

The DVR still applies its global TF in this mode. Per-ray branch classification,
applying local TFs, linked slice/3D picking and CPU/GPU agreement are stage 5.
Cancellation tubes and reversible field changes remain additional stage 6.
Original HU are never modified by these display operations.

## Acceptance

- Compare critical signatures, native ownership partitions and cut/arc counts with
  the exact band reference on 256 binary cells, seeded neighboring cells,
  constants and fractional/physical fixtures.
- Compare Algorithm 1 lookup with exact global band lookup, and Fenwick support
  measures with direct ancestor accumulation. Test rounded ranks, cancellation
  and budget refusal.
- The viewer smoke labels only one of two peaks. It must still show all 45 native
  samples, three nodes and two arcs, select a branch and produce an OpenGL frame.

Run `ctest --test-dir build --output-on-failure -R 'trilinear|branch|volume_lighting'`.
The viewer smoke is registered with GPU tests and an available Python interpreter.
