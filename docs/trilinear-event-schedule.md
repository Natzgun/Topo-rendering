# Exact global event-height batches

`trilinearEventSchedule` constructs an exactly ordered, conservative schedule
of possible topology-change heights on the complete CT box. It records every
native vertex value, each canonical face's interior stationary value (or constant
face value), and the [exact interior stationary values](trilinear-stationary-values.md)
of every cell. It does **not** construct join/split trees or their incidence.

## Ordering and provenance

- Original grid coordinates identify vertices and cells. A face is identified
  once by its minimal grid corner and normal axis, including boundary faces.
- Bilinear face values use `a-b*c/d` at `u=-c/d,v=-b/d` when both coordinates are
  strictly interior. A constant face contributes its unmodified plateau value.
- Interior values use exact rational/radical arithmetic, never rounded values
  from the guarded saddle detector. No HU samples or organ labels are modified.
- Equal values occupy one batch, but each spatial occurrence remains separate.
  Provenance sorting within a batch is bookkeeping, **not scalar perturbation**.

The schedule is conservative because regular vertex heights are retained too.
Restrictions to open grid strata supply all candidates: edges are linear, so
their only stationary case is a constant edge whose value is already present at
its vertices; face/body restrictions are enumerated exactly. Thus no new height
is required for constant edges or non-isolated stationary sets. One height may
contain disconnected critical sets and multiple simultaneous events.

## Validation and delivery boundary

Run `ctest --test-dir build -R trilinear_event_schedule --output-on-failure`.
Fixtures verify a shared saddle face appears once, distinct boundary faces remain,
constant-cell occurrences stay in one unperturbed batch, non-dyadic rational
face/body values agree exactly, and irrational body values retain their exact
order. Count-budget failures are explicit and do not return a truncated schedule.

The default budget is one million occurrences, **not** one million bytes. This
reference implementation materializes multiprecision values and does not claim
production-scale CT preprocessing performance. Raising the budget requires memory
measurement; a large CT may intentionally exceed the default before allocation.

**Still pending:** resolve connectivity/incidence of each equal-height event set,
evaluate the necessary algebraic thresholds without binary64 rounding, construct
and combine join/split trees, preserve position-to-region ownership, and build the
branch hierarchy. The isosurface-component reference is ready for tree acceptance,
but no full trilinear contour tree or viewer integration is claimed yet.
