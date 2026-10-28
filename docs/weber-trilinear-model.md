# Full-CT trilinear topology: model and delivery boundaries

The target is Weber et al.'s trilinear topology on the complete CT box, with organ
labels retained as annotations, not used to cut the analysis domain. The existing
**Contour tree (PL)** viewer remains unchanged. The new CPU field is a foundation,
**not yet a trilinear contour tree or a new viewer mode**.

## Scalar-field contract

`TrilinearField` borrows an immutable `MedicalVolume`, without copying/resampling
HU or labels. Original sample centers are integer grid vertices. The domain is
`[0,nx-1] × [0,ny-1] × [0,nz-1]`; it contains `(nx-1)(ny-1)(nz-1)` hexahedra.
There is no half-voxel padding or inferred exterior tissue. Each dimension must
have at least two samples. `vertexIndex` retains original CT linear indices.

In a unit cell, with `B0(t)=1-t` and `B1(t)=t`, the field is
`f(x,y,z) = sum(v_ijk Bi(x) Bj(y) Bk(z))`. Corners are ordered `i+2j+4k`.
Adjacent cells share a bilinear face. Derivatives are in index/cell coordinates,
not patient-space gradients; use the inverse transpose of the affine's linear
part for physical gradients. Outside/nonfinite queries return no sample.

`TrilinearCell::bracket` implements Section V, Algorithm 1: choose ascending and
descending axis-parallel paths through the sample and continue them to vertices.
These are not necessarily the cell's global extrema. They will support lookup
in a future branch hierarchy; they do **not** replace critical-point detection.

## Independently reviewable stages

1. **Implemented:** native full-CT field, analytical derivatives and Algorithm 1
   endpoints, with analytical polynomial, face/body saddle and native-data tests.
2. **In progress:** face saddle detection and shared-face identity are implemented.
   Interior saddles and validated cell connectivity still follow. Six-neighbor
   sample edges are insufficient; unresolved predicates must not fabricate edges.
3. Build the full tree and vertex/region map, then the branch hierarchy. Keep
   symbolic tie handling distinct from intentional feature simplification.
4. Add measured branch volume/priority and linked selection. Persistence is scalar
   amplitude, not spatial size; report whether measures include descendants and
   whether continuous volume is estimated. Preserve small features on demand.
5. Integrate GPU lookup using the same field and verify CPU/GPU agreement before
   exposing the new mode. Scalar cancellation tubes remain a separate feature.

A critical node is not an anatomical volume. A small selected region may be real,
noise, a selection-scale issue, or optical occlusion. Changing interpolants is not
evidence that any particular historic selection is fixed.

## Local face events

A face restricts the field to `a+b*u+c*v+d*u*v`. When `d != 0`, the only
possible interior stationary point is `(u,v)=(-c/d,-b/d)`; its Hessian has
eigenvalues of opposite sign. Only points strictly inside the face are retained.
Affine and constant faces need no isolated saddle. Face identity is the global
lower grid vertex plus normal axis, independent of which incident cell visits it.
The same face's coefficients use the same four samples in the same order.

`trilinearFaceSaddle` uses long-double arithmetic for the predicate and reports
`Uncertain` for an interior candidate within `1e-12` of an edge, rather than
snapping it. This is a floating-point guard, not an exact-arithmetic certificate.
The API reports face events only; these alone are not complete cell topology.

## Verification and references

Run `ctest --test-dir build -R trilinear_field --output-on-failure`.
Optional native-data check: `./build/trilinear_field_tests ct-org`.
No viewer behavior changes in this stage; the real-data harness exercises the
field directly. Memory for the complete tree must be measured before integration.

Basis: Weber et al., *Topology-controlled Volume Rendering* (2006), Section III
(trilinear cell connectivity and branch hierarchy), Section V / Algorithm 1
(sample lookup), and Section VIII / Figures 7 and 11 (hypervolume priorities).
For the construction stage, follow their cited Nielson [12], Carr et al. [18],
Pascucci and Cole-McLaughlin [19], and Carr [40]; this document does not claim an
implemented saddle solver or scalar simplification.
