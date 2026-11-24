# Architecture

The CPU core has no OpenGL dependency. `Application` hosts the teaching surface
view and a separate `MedicalView` workspace.

| Module | Responsibility |
|---|---|
| `src/geometry/Surface.cpp` | Welded surface meshes and normals |
| `src/topology/Graph.cpp` | Reference Reeb models; graph components and cycle rank |
| `src/topology/LevelSet.cpp` | Plane/triangle intersections, shared endpoint IDs, component counts |
| `src/topology/Mapper.cpp` | Interval-induced mesh components and shared-membership edges |
| `src/medical/Volume.cpp` | NIfTI scaling/alignment, organ crops, source IDs and physical coordinates |
| `src/medical/VolumeRoi.cpp` | Physical-margin rectangular crops shared by all medical viewer algorithms |
| `src/medical/VolumeTopology.cpp` | Native 6-neighbor Mapper, merge/split forests and band quotient |
| `src/medical/TrilinearProductionTree.cpp` | Native trilinear contour tree, compact sweeps and reduction |
| `include/topology/medical/ContourRegion.hpp` / `src/medical/ContourBranches.cpp` | Region IDs and branch hierarchy shared by trilinear construction and rendering |
| `src/medical/IntensityExample.cpp` / `src/app/IntensityView.cpp` | Synthetic HU volume and teaching sweep; reuses computed merge trees and opt-in sublevel rendering |
| `src/topology/GraphLayout.cpp` | Full-graph subtree lanes, 2D pan/zoom transforms, optional 3D layout and picking |
| `src/graphics/` | OpenGL resources, surface/graph rendering, DVR and slices |

## Data flow and ownership

```text
Surface -> SurfaceMesh -> Mapper / level-set cuts -> Renderer
Shape -----------------> reference Reeb graph ----> Renderer

CT + labels -> MedicalVolume -> OrganVolume -> scalar field -> graph
                                     ^                          |
                                     +----- node members -------+
                                              |
                                       DVR mask + CT slice
```

`OrganVolume::sourceIds` maps crop indices back to the original CT without
resampling. Height uses the affine's patient Z; display settings never alter
the analysis scalar. Node connectivity is independent of layout coordinates.

The medical viewer selects a filled rectangular box around the chosen organ,
with a default 20 mm physical margin, or the explicit full CT box. LiST liver and
tumor labels are enclosed together. All samples inside participate in Mapper,
TTK merge, split and Reeb, not just label members; `cropRectangularVolume`
sets the mask to one and preserves HU, source IDs and the translated affine.
Trilinear construction borrows a retained `MedicalVolume` of the same box. The
legacy `cropOrgan` API remains available for explicit masked-domain experiments,
but it is no longer the viewer's analysis path. Changing methods preserves the
chosen box and margin. Discrete graphs and trilinear trees have separate persistent caches.

CT loading and topology run on a worker sharing immutable source data. The GUI
thread receives results and uploads textures. Filtering changes only the drawn
graph, not its computed statistics. OpenGL wrappers are non-copyable RAII
objects; resources must be destroyed before the window/context.

The worker lays out the complete graph before display filtering. Scalar Y is
unchanged; a spanning forest assigns lanes without deleting cyclic edges.
The 2D renderer and picking share `GraphView2D` bounds, including cursor-anchored
zoom and pan. 3D layout is computed only when requested.

## Algorithm contracts

- Mesh seams and poles share vertex IDs; duplicated seams create false
  components. Critical cuts can degenerate and are not regular-loop counts.
- TTK builds merge, split and Reeb graphs on a piecewise-linear triangulation
  of the rectangular sample grid. The adapter inserts selectable superarc
  markers to carry TTK sample memberships without changing connectivity.
- Contour extraction uses the native trilinear HU field on a rectangular box.
  Samples are integer-grid corners; labels are annotations, not domain holes.
  The former tetrahedral PL implementation and its masked-domain guard are removed.
- Augmented join/split trees combine by leaf pruning. Connected equal-height
  edges contract before regular degree-two points are suppressed. Exact critical
  values decide topology; rounded display heights do not.

## Rendering and verification

OpenGL 3.3 uses viewport/scissor isolation. `color.*` renders surfaces and graph
edge ribbons; `graph_node.*` draws spherical impostors with fragment depth.
`volume.*` ray marches the analyzed box and draws native slices. Density uses linear
`R32F`; masks use nearest `R8`, and analysis scalars use nearest `R32F`.
DVR opacity accounts for physical sample length on anisotropic grids.

`TopologyTests.cpp` checks mesh/cut/reference invariants. `MedicalTests.cpp`
checks scaling, provenance, Mapper membership, merge/split filtrations and 3D
picking. `IntensityTests.cpp` verifies the known 20/25/60/90 HU events, sublevel
components and original-voxel selection. `TrilinearProductionTreeTests.cpp` and
`TrilinearContourTreeTests.cpp` check native construction against the bounded
reference; GPU and UI tests exercise trilinear ownership and linked selection.

To add a surface, register its class, `Shape`, factory and UI entry; derive its
reference graph and add mesh/slice tests. Imported surfaces need a general Reeb
extractor rather than reuse of these reference models.
