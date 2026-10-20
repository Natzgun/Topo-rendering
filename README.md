# Topology Lab

An educational C++ / OpenGL application for exploring **Reeb graphs and Mapper**.
The left view shows a surface and its horizontal level set; the right view shows
the corresponding graph. Both views are drawn with OpenGL 3.3 core. Dear ImGui
provides the controls and explanatory text.

## Run

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug
cmake --build build -j 4
./build/topology_lab
```

Dependencies: Linux desktop OpenGL development headers/libraries, GLFW 3,
GLM headers, pkg-config, CMake 3.20+, and a C++17 compiler. Dear ImGui is already
provided in `vendor/imgui`. There are no network downloads at configure time.
CGAL is not needed for these explicit educational examples.

The shader directory is resolved from the source tree at build time: keep
`shaders/` available, and reconfigure CMake if you move the project.

## First experiment: a torus

1. Keep **Vertical torus** and **Reeb graph** selected.
2. Press **Reset**, then **Play**. Watch the gold horizontal cut rise.
3. Near the bottom, the cut has **one connected loop**. Through the hole it has
   **two**, and near the top it has **one** again.
4. Compare those loops with the gold points on the graph. The split and merge
   explain its cycle. **Next event** jumps to a critical height.
5. Select **Branched torus** to see the handle's cycle followed by a short side
   branch and two higher peaks, as in the sketch. Move the sweep past each fork.
6. Switch to **Mapper**. Change the number of intervals and their overlap.
   Click a graph node: the surface vertices belonging to that cluster turn gold.

The surface uses a blue–turquoise–orange height palette. Gold contours are drawn
in **x-ray mode** so their hidden sides remain visible. Future graph portions are
dimmed when **Progressive graph** is enabled; this is a sweep visualization of a
graph already built in memory, not an online Reeb computation.

| Control | Action |
|---|---|
| Drag in the surface view | Orbit the camera |
| Scroll in the surface view | Zoom |
| Height slider | Move the horizontal cutting plane |
| Play / Pause or Space | Animate / pause the sweep |
| Reset or R | Return to the minimum height |
| Next event | Jump to the next reference critical height (approximate for the branched torus) |
| Click a Mapper node | Highlight its mesh-vertex cluster |
| Click empty graph space / Clear | Clear the selection |
| Escape | Close the viewer |

Keyboard shortcuts apply when a GUI widget is not capturing keyboard input.
Camera rotation changes only the viewpoint: the scalar field stays
**f(x, y, z) = y** in world coordinates.

## What is exact, and what is sampled?

### Reeb: reference examples

The Reeb graph identifies two surface points when they have the same scalar
value **and belong to the same connected component of that level set**.
It does not collapse all points of the same height into a single point.

`analyticReebGraph()` constructs reference graphs for the explicit surfaces:

| Surface and height field | Regular level sets | Reeb graph |
|---|---|---|
| Vertical torus, `f = y` | One → two → one circles | One cycle with two tails |
| Sphere, `f = y` | One circle | An interval |
| Horizontal torus, `f = y` | Two concentric circles | One cycle without tails |
| Branched torus, `f = y` | One → two → one → two → three loops | One cycle, a side peak and two upper peaks |

The vertical torus has major radius `R = 1.25`, minor radius `r = 0.48`, and
critical heights `-(R+r), -(R-r), R-r, R+r`.
The horizontal torus has **critical circles** at `y = -r` and `y = r`
(a Morse–Bott example), rather than isolated minimum/maximum points.
Its two graph edges connect the same pair of nodes: keeping both edges matters.

These graphs are **not extracted from arbitrary triangle meshes**. This first
version intentionally separates the mathematical reference model from the
sampled algorithms. The displayed gold contours *are* computed by intersecting
the triangle mesh with the plane. Critical cuts can degenerate; the UI labels
those levels instead of treating their segment count as a regular-loop count.

The **branched torus** is a height-deformed, genus-one torus. Its localized
upper lifts create three distinct peaks without adding another handle. Its
reference graph encodes the checked branching structure, but the displayed
critical heights are *approximate* for this procedural model, not an analytic
Morse calculation. At regular heights near `1.30`, `1.65`, `1.85`, `2.00` and
`2.12`, the sampled cut contains `1`, `2`, `3`, `2` and `1` loops respectively.
This is an example inspired by the sketch, not a reconstruction of its exact
hand-drawn geometry. The original three examples retain their analytic models.

### Mapper: computed from mesh samples

`MapperBuilder` implements graph-based Mapper:

1. Evaluate height at each mesh vertex.
2. Cover the height range by overlapping, equal-width intervals.
3. For each interval, keep the vertices whose heights lie inside it.
4. Find connected components using mesh edges **with both endpoints in that
   interval**. Each component becomes a node.
5. Connect nodes when their clusters share at least one original vertex ID.

The UI shows the overlapping cover as alternating vertical bars beside the graph.
The overlap control is a fraction of **interval width**, not of the full range.
It stays below `0.5`, avoiding triple overlap in this equal-step cover. We draw
the nerve's graph (its 1-skeleton). Node height is the cluster's mean scalar value;
horizontal node position is just a layout choice, not part of the topology.

This is clustering by **mesh adjacency**, not DBSCAN or distance-based clustering
of an unstructured point cloud. Vertices are sampled: narrow intervals or small
overlap may miss shared samples and disconnect Mapper even on a connected
surface. Try increasing mesh density or overlap and observe the effect.
Matching the analytic graph is not guaranteed for arbitrary settings.

Gold centers in Mapper indicate cover intervals containing the current height;
their count is **not** the number of components of an exact level set.
The displayed cycle count is the graph invariant `E - V + C`, not a general
estimator of surface genus or a guarantee about arbitrary datasets.

## Read the code in this order

| Area | Responsibility | Starting file |
|---|---|---|
| Geometry | Abstract surface, sphere/torus generation, welded mesh connectivity | `include/topology/geometry/Surface.hpp` |
| Level sets | Triangle/plane intersections and contour connectivity | `src/topology/LevelSet.cpp` |
| Reeb models | Graph structure and explicit reference examples | `src/topology/Graph.cpp` |
| Mapper | Interval cover, BFS clusters, shared-membership edges | `src/topology/Mapper.cpp` |
| OpenGL resources | Window/context, shader program, VAO/VBO/EBO ownership | `src/graphics/` |
| Rendering | 3D surface and 2D graph in separate viewports | `src/graphics/Renderer.cpp` |
| GLSL | Position transformation, lighting, sweep dimming | `shaders/color.vert`, `shaders/color.frag` |
| Application | State, controls, input, frame orchestration | `src/app/Application.cpp` |

For an OpenGL learning path, see [docs/architecture.md](docs/architecture.md).
`Surface` is the mathematical abstraction; the renderer consumes a plain
`SurfaceMesh`. Geometry and topology code do not include OpenGL or ImGui.

## Verify

```bash
ctest --test-dir build --output-on-failure
./build/topology_lab --smoke-test
```

The CPU tests check closed mesh seams, Euler characteristics, Reeb cycle counts,
Mapper cover membership, connected clusters, exact edge/shared-vertex
correspondence, default Mapper topology, and regular/zero-height slices.
They also check the branched model's graph degrees and level-set components at
multiple heights and mesh densities. Sparse overlaps may produce disconnected graphs.
Checks remain active in Release builds.

The smoke test creates a hidden OpenGL window, renders all four surfaces in
both modes, exercises selection and wireframe, and checks OpenGL errors across
32 frames. It requires a working display and OpenGL driver, even though its
window is hidden.

To test the mathematical core without OpenGL or a display:

```bash
cmake -S . -B build-core -DTOPOLOGY_BUILD_VIEWER=OFF
cmake --build build-core -j 4
ctest --test-dir build-core --output-on-failure
```

For a reproducible render:

```bash
./build/topology_lab --shape torus --mode mapper --frames 3 --screenshot build/mapper.ppm
```

`--shape` accepts `torus`, `sphere`, `horizontal`, or `branched`; `--mode` accepts `reeb` or
`mapper`. Screenshot output is binary PPM. `--help` lists all options.

## Scope

This is a learning viewer for explicit surfaces and a fixed height function.
General mesh Reeb extraction, point-cloud clustering methods, CT/DICOM loading,
and contour trees are not implemented. A useful next step is to compare the
reference Reeb graph with Mapper while varying one sampling/cover parameter
at a time and recording when the graph changes.
