# Exact interior stationary values for the event schedule

`trilinearBodyStationaryValues` returns all distinct scalar values attained by
stationary points in the **open** unit cell. Values are exact `a+b*sqrt(d)` with
rational coefficients and exact ordering. A continuum flag explicitly distinguishes
non-isolated critical sets. This API supplies event heights, **not** their index,
connected critical-set decomposition, position/arc ownership or merge incidence.
The guarded body-point detector remains diagnostic and is not called here.

## Exhaustive algebraic cases

Write `f=a+b*x+c*y+d*z+e*x*y+g*x*z+h*y*z+k*x*y*z` using exact Boolean-lattice
differences of the corner samples.

If `k=0`, the stationary equations form an affine system whose symmetric
zero-diagonal Hessian has rank 0, 2 or 3. Exact Gaussian elimination rejects
inconsistent equations. Rank 3 gives one rational point; rank 2 gives an affine
line, clipped against strict coordinate bounds by a rational parameter interval.
The field is constant on that line because its gradient vanishes along it.
Rank 0 is either inconsistent or a constant cell.

If `k!=0`, set `X=x+h/k`, `Y=y+g/k`, `Z=z+e/k`. The field becomes
`A+B*X+C*Y+D*Z+k*X*Y*Z`, where
`B=b-e*g/k`, `C=c-e*h/k`, `D=d-g*h/k`.
Its stationary equations are `k*Y*Z=-B`, `k*X*Z=-C`, `k*X*Y=-D`.

| Nonzero coefficients among B,C,D | Stationary set |
|---|---|
| Three | `X=+/-sqrt(-C*D/(k*B))`, `Y=-D/(k*X)`, `Z=-C/(k*X)`; require a positive radicand and strict interior coordinates |
| Two | Impossible: the nonzero product equations contradict the zero one |
| One, e.g. B | `X=0`, `Y*Z=-B/k`; require the X plane inside and the nonzero product strictly inside the open Y/Z rectangle's product range |
| Zero | Union of the shifted coordinate axes; at least two fixed zero coordinates must lie strictly inside the cube |

For three nonzero coefficients the stationary value is `A+2*B*X`; otherwise
it is `A`. Thus even stationary hyperbolas/axes contribute an exact value without
fabricating isolated saddles or applying an HU perturbation. Multiple disconnected
pieces of one stationary continuum may share this value: one returned value is
**not** a claim that they form one topological event node.

## Verification and remaining boundary

`ctest --test-dir build -R trilinear_stationary_values --output-on-failure`
checks rational and irrational isolated events, constants, lines, hyperbolas,
crossing axes, boundary/exterior rejection, inconsistent gradients and all 48
cube symmetries on eight seeded fields. The case argument above supplies
completeness; symmetry agreement alone does not.

The [global schedule](trilinear-event-schedule.md) adds face/vertex values and exact
equal-height batches. The [reference tree](trilinear-reference-tree.md) uses exact
rational bands for incidence and join/split construction. A binary64 threshold
query alone cannot evaluate topology at an irrational event height.
