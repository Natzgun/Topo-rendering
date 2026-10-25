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
| `src/medical/VolumeTopology.cpp` | Native 6-neighbor Mapper, merge/split forests and band quotient |
| `src/medical/ContourTree.cpp` | Continuous PL contour forest with a tunnel-domain guard |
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
- Merge/split process equal-valued voxel batches together. A node selects its
  accumulated branch region; terminal roots select their extremal plateau.
- Contour extraction treats occupied voxels as closed cubes, each divided into
  twelve conforming tetrahedra. Native center samples remain; shared corners
  average incident HU or use affine-derived height. Geometric contacts can
  connect cubes that the six-neighbor center graph keeps separate.
- Augmented join/split trees combine by leaf pruning. Equal-valued arcs collapse
  before regular degree-two points are suppressed. Node ROIs contain original
  center voxels on incident arcs and may overlap.
- Cubical Euler characteristic, domain components, and bounded complement
  components certify zero first Betti number. Tunnels cause explicit rejection;
  no cycles are cut to fabricate a contour tree.

## Rendering and verification

OpenGL 3.3 uses viewport/scissor isolation. `color.*` renders surfaces and graph
edge ribbons; `graph_node.*` draws spherical impostors with fragment depth.
`volume.*` ray marches the organ and draws native slices. Density uses linear
`R32F`; masks use nearest `R8`, and analysis scalars use nearest `R32F`.
DVR opacity accounts for physical sample length on anisotropic grids.

`TopologyTests.cpp` checks mesh/cut/reference invariants. `MedicalTests.cpp`
checks scaling, provenance, Mapper membership, merge/split filtrations and 3D
picking. `IntensityTests.cpp` verifies the known 20/25/60/90 HU events, sublevel
components and original-voxel selection. `ContourTests.cpp` compares contour arcs with independent tetrahedral
level-set intersections and checks plateaus, cavities and tunnel rejection.

To add a surface, register its class, `Shape`, factory and UI entry; derive its
reference graph and add mesh/slice tests. Imported surfaces need a general Reeb
extractor rather than reuse of these reference models.
