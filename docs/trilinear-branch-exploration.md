# Trilinear branch hierarchy and exploration measures

`TrilinearExploration` decomposes the reference contour tree into persistence-
ordered branches with parent/child relations and native sample ownership.
The existing branch pruner receives separate exact node-order and HU-persistence
callbacks: rounded display ranks never decide ordering or HU persistence.
The former PL constructor has been removed; the branch pruner remains shared.

## Defined measures

| Measure | Definition | Units |
|---|---|---|
| Persistence | Absolute difference of extremum and attachment heights | HU |
| Native support volume | Sum of clipped native dual-cell weights | mm³ |
| Native support hypervolume | Sum of `weight*abs(nativeHU-attachmentHU)` | HU·mm³ |

For a sample-center box, a native vertex's weight is `abs(det(patientAffine3x3))`
times 1/2 for each coordinate on the box boundary. Exclusive branch weights
partition the physical box volume `(nx-1)*(ny-1)*(nz-1)*abs(det)`; they do not add
half-voxel padding. The affine is in millimetres, as normalized by the NIfTI loader,
and may include shear/reflection. Node-owned samples follow surviving-parent
ownership; subtree measures include descendants and therefore overlap ancestors.
Subtree hypervolume always uses the **selected ancestor's** attachment baseline,
not a sum of children measured against different baselines.

**Support measures are not exact continuous branch volumes/integrals.** They are
native-grid quadrature estimates for those continuous quantities. A continuous
branch can have no native vertices and hence zero support volume despite occupying
space. Do not delete such a feature or interpret a zero estimate as proof of emptiness.
Persistence/reporting metrics use long-double approximations refined by exact
rational comparisons; they never decide scalar-field connectivity or modify HU.

## Exploration without scalar simplification

Production support aggregation uses HU-ordered Euler-subtree/Fenwick sums instead
of walking all ancestors for every sample. Integral native HU use exact counting
order, not quantization. Fractional HU remain unchanged. The production work budget
counts native samples; the reference budget counts ancestor accumulations.
Hierarchy construction and aggregation support cancellation callbacks.

`representatives(criterion,threshold)` supports HU persistence, subtree support
volume or support hypervolume. Roots always survive; hiding a parent hides its
descendants. This groups branches for display only and never changes the tree,
HU field, ownership or saved TF edits. `parentOrSelf` expands a selection toward
its parent; `selectNative` returns exclusive or descendant-inclusive original IDs.

The existing `BranchTransfer` accepts this hierarchy. Assign its representatives
from the chosen criterion: missing overrides inherit from the nearest visible
ancestor. Restoring detail restores child overrides. `hierarchy.display` builds
coarse graph connectivity from `trilinearOrderingGraph`; those rank coordinates
are not HU axis labels and are not exposed as a new viewer mode.

Run `ctest --test-dir build -R 'trilinear_branch|branch_invariants|transfer_function'`.
Tests cover anisotropic/sheared/reflected physical affines, exclusive partition
conservation, subtree expansion, hypervolume baselines, criterion switching,
parent selection and reversible TF inheritance. For actual continuous geometry,
use the [bounded volume/integral reference](trilinear-continuous-measures.md), not
the support estimates. The [event-driven constructor and branch UI](trilinear-production-tree.md)
are implemented separately, with full-CT acceptance still pending. GPU trilinear
rendering is stage 5, not a reuse of PL classification.
