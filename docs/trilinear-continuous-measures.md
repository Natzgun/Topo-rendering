# Bounded continuous branch volume and hypervolume

`trilinearContinuousMeasures` measures the **continuous** trilinear branch regions,
not native support quadrature. It returns exact rational volume intervals in mm³
and exact rational/radical hypervolume intervals in HU·mm³. Work limits leave an
explicit unresolved volume instead of silently approximating it as zero.

## Acceptance certificate

Each adaptive box stays inside one native trilinear cell. Its exact scalar range
is bounded by its eight exact corner values. If a nonconstant box contains no
candidate critical height strictly inside that range, all interior scalar values
lie in one regular interval. Its connected interior therefore maps to a single
open contour arc and branch. Constant boxes map to one level-node region.
Boundary-only contacts have zero three-dimensional measure.

One exact reference point lookup identifies that owner. A point that cannot be
represented at the requested binary64 position is not rounded onto a boundary:
the box remains unresolved. Boxes crossing a candidate height are bisected along
cycling axes, subject to depth/work/query limits. No tetrahedral field replaces
the trilinear interpolant. Candidate heights that are regular merely cause extra
refinement, not incorrect acceptance.

The physical box volume is its exact rational index volume times the absolute
exact determinant of the supplied binary32 patient affine. For an accepted box,
trilinear integration gives the average of its eight corner values. Every branch
attachment is a candidate height, so `f-attachment` has a fixed sign in an accepted
interior. Thus `volume*abs(meanHU-attachmentHU)` is its exact hypervolume integral.
Ancestor integrals use each ancestor's own attachment, not children's baselines.

## Honest bounds and conservation

Accepted boxes add to exclusive owners and ancestor-inclusive lower bounds.
Let U be the remaining unclassified physical volume. Each region's volume upper
bound is its lower bound plus U; its hypervolume upper bound adds
`U*max(abs(globalMin-attachment),abs(globalMax-attachment))`. These conservative
intervals can be loose, but never mistake an unclassified region for empty space.
Exclusive accepted volumes plus U equal the full box volume exactly.
`converged` means U is within the explicitly requested absolute mm³ tolerance;
it does not imply all individual bounds have zero width.

Tests include a two-peak field where a child's support estimate is **1 mm³** but
its exact continuous branch volume is **8 mm³**, exact attachment-relative integrals,
affine shear/reflection, zero-work uncertainty and refinement around irrational
saddles. This distinction is why sample counts cannot substitute for branch size.

This is a bounded CPU correctness reference using global band lookups. Production
full-CT integration and viewer/GPU use remain separate work.

## Conservative detail selection

`trilinearContinuousRepresentatives` supports volume or hypervolume thresholds
in their respective physical units. A branch is hidden only if its entire
inclusive upper bound is below threshold. Potentially significant unresolved
branches remain visible, along with all ancestors needed for a connected
hierarchical display. Roots always survive; TF overrides and native HU remain
untouched. Returned representatives work with the existing inherited-TF layer.
