# Native trilinear tree construction and branch exploration

An event-driven CPU constructor and **Contour tree (trilinear)** analysis mode
are implemented. The viewer defaults to a rectangular selected-organ ROI with
a 20 mm physical margin; native HU are preserved without masking or resampling.
Full `volume-8` construction is undergoing acceptance; small-fixture success alone
does not close that gate. GPU trilinear classification remains stage 5.

## Run

```bash
./build-core/trilinear_production
./build-core/trilinear_production --ct-dir ct-org
./build-core/trilinear_production --ct-dir ct-org --kernel-threads 8 --explore
./build/topology_lab --ct --ct-dir ct-org --medical-mode trilinear
./build/topology_lab --ct --ct-dir ct-org --medical-mode trilinear --full-ct
```

The headless default is the two-peak example. Headless real-data commands still
use the complete CT. The viewer accepts `--roi-margin-mm 0..100` or `--full-ct`,
and **Domain / ROI... → Preview domain** changes the domain interactively. The
interactive viewer shows CT first; **Compute tree** starts exact construction
without hiding the volume or slices. LiST liver/tumor selections enclose both
labels by default; `--roi-selected-label` or custom bounds support a smaller local
box. See [local CT exploration](medical-local-exploration.md). Other selections use their own label.
All samples inside the box, including background, belong to the analysis domain.
The crop affine preserves original patient coordinates; the header reports its
original-index offset. A cropped tree is not guaranteed to match the full-CT tree.
The margin is clipped at acquisition boundaries, not a clinical safety margin.
SIGINT cancels headless construction;
the viewer shows worker progress and a Cancel button. Trilinear is the only
maintained contour-tree implementation.
`--explore` also constructs the branch hierarchy, native support measures and
bounded continuous measures while retaining the same completed tree in memory.

Independent interior kernels are compiled in bounded batches with at most eight
workers by default. `--kernel-threads 1` selects serial preprocessing for comparison;
values 1..64 are supported. All callbacks and global event insertion stay on the
coordinator thread. Serial and parallel construction must produce identical exact
nodes, arcs and native owners.

`--profile` reports cumulative filtering/kernel worker-seconds separately from
batch preparation/coordinator wall-seconds. Worker times sum across threads; they
are not elapsed-time estimates. Profiling is opt-in to avoid per-cell clock calls
in normal construction.

## Persistent viewer cache

The viewer saves completed production trees under `<ct-dir>/.cache/trilinear-v1/`.
Entries are keyed by SHA-256 of analyzed HU, dimensions, patient affine and a
format/algorithm version. Identical fields share entries even across Debug and
Release builds. Labels and display settings do not affect a tree; a different
ROI only requires rebuilding when its resulting analyzed field changes.

Exact rational/radical coefficients, arcs and native ownership are persisted;
no pointers or rounded critical heights are stored. Lookup indices are restored
against the current retained field. Payload checksums, structural checks and
allocation budgets reject corrupt or incompatible entries and rebuild normally.
Unique temporary files and atomic replacement prevent interrupted/concurrent
writes from publishing partial trees. Cache I/O errors are nonfatal and reported
in **Domain / ROI...** and the console. Cancellation still propagates.

**Compute tree** reuses the cache. **Domain / ROI... → Rebuild tree (ignore cache)**
replaces the matching entry after successful construction. The cache has no
automatic eviction: old ROI entries consume disk space until removed. Native
ownership alone takes five bytes per analyzed sample, plus exact tree records.
Deleting this dedicated cache directory only removes derived data.

The first run must finish the tree; partial cell processing cannot be resumed.
Branch hierarchy/support measures, bounded continuous measures, TF edits and GPU
resources are not cached. A cache hit still hashes/reads data and refreshes native
branch results and GPU resources; continuous bounds are now opt-in in the viewer.
Full-data speedup remains to be measured. Increment the cache
version whenever production construction semantics or serialization changes.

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
now assemble their cube quotient directly from exact local bands and cube-edge
incidence, without global-grid wrappers or additional separator-level passes.
The same bands supply face portal ownership. Neighboring cells reuse canonical
face values, and local-to-global ID scratch is reused across cells.

The former global-reference one-cell constructor remains available as
`trilinearCellKernelReference`. Differential tests compare critical signatures and
corner/face portal filtration partitions, including all 6,561 ternary cells.
This remains an exact band-based method, not a closed-form analytical classifier.
On one release corpus run its kernel-only time was 1.50 s versus 3.05 s for the
reference; this is **not** a full-CT throughput claim.

`trilinearProductionSample` evaluates the tensor field and Algorithm 1 endpoint
decisions exactly at binary64 index positions. Descending/ascending native
endpoints identify a reduced-tree path; exact heights along that path identify the
query node or arc. It does not recompute a global band table.

The tree borrows an immutable `MedicalVolume`, which must outlive it. The viewer
retains shared ownership. Exact node comparisons, not rounded display ranks,
govern branch pruning. Display positions are never TF inputs or topology predicates.

## Memory, progress and cancellation

`TrilinearBuildOptions` bounds graph, sweep and combined working-container
allocations and provides progress/cancellation callbacks. Critical output is
precounted and reserved once; its storage is checked against the live graph and
actual scratch capacities before allocation. These bounds exclude the borrowed CT,
arbitrary-precision heap allocations, display copies and GPU resources: they are
**not** a whole-process RSS guarantee. Budget refusal is explicit, never a reason
to silently crop, quantize or reduce resolution.
Paged adjacency/event storage keeps old payload blocks in place when it grows,
avoiding temporary multi-gigabyte vector copies. Only small pointer tables move;
their transient allocation is included in the graph-container check.
Rational events store only their rational payload, not two unused radical terms.
Shared widget links are deduplicated. Critical heights are read directly from the
reduced nodes rather than copied into a second full event schedule.
Reduction assigns owners along long regular chains with a second walk rather
than retaining a path-sized temporary vector. The combine work stack is reserved
once and bounded by its queued-node flags; these traversals do not hide growth
transients beyond the planned scratch storage.

## Branch exploration, not field simplification

The branch window supports persistence, native support estimates and conservative
continuous volume/hypervolume bounds, with adjustable detail and Show all branches.
It reports exclusive/descendant-inclusive support, continuous uncertainty, parent
selection, local TF creation and inheritance. Hidden children retain edits.
Continuous bounds run on a separate worker only after **Compute continuous bounds
(optional)** is requested; native branch exploration does not wait for them.

Support metrics are quadrature estimates on clipped native dual cells. Production
subtree hypervolume uses each ancestor's own attachment through HU-ordered
Euler-subtree/Fenwick sums, not a per-sample ancestor walk. Counting order is used
only for already integral native HU; nonintegral samples are sorted without
quantization. Reporting arithmetic never decides field topology.

Continuous integration retains exact bounds and explicit unresolved volume. Lazy
cell seeding avoids allocating an adaptive box for every native cell. Nonzero
uncertainty is not shown as a completed integral. Continuous-bound detail criteria
preserve potentially significant unresolved branches.

The [native GPU path](trilinear-gpu.md) now applies branch TFs during trilinear
rays and links tree/slice/3D selection. Uncertified GPU samples are explicit rather
than guessed; CPU query fallbacks remain exact. Full-CT performance and uncertainty
coverage are still pending acceptance.
Cancellation tubes and reversible field changes remain additional stage 6.
Original HU are never modified by these display operations.

## Acceptance

- Compare critical signatures, native ownership partitions and cut/arc counts with
  the exact band reference on 256 binary cells, seeded neighboring cells,
  constants and fractional/physical fixtures.
- Compare Algorithm 1 lookup with exact global band lookup, and Fenwick support
  measures with direct ancestor accumulation. Test rounded ranks, cancellation
  and budget refusal.
- The viewer smoke exercises the default margin, a zero-margin box around either
  organ, the full-CT override, and a LiST tumor selection enclosing both liver and
  tumor. It selects a branch and renders fixtures with cropped and full domains.

Run `ctest --test-dir build --output-on-failure -R 'trilinear|branch|volume_lighting'`.
The viewer smoke is registered with GPU tests and an available Python interpreter.

The [stage-5 CPU ray reference](trilinear-ray-reference.md) now applies branch TFs
after exact sample classification. It also resolves uncertain queries from the
native GPU path. GPU tests cover regular samples, plateaus, boundaries, explicit
degenerate fallback, local/inherited TFs and physical opacity.
