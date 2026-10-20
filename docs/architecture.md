# How the viewer fits together

Start with the CPU surface definition, follow the data into OpenGL, then study
the topology algorithms. The mathematical core is independently testable.

```text
Surface (abstract)
  ├─ TorusSurface
  └─ SphereSurface
          │ triangulate()
          ▼
     SurfaceMesh ──────────► MapperBuilder ───► Graph
          │                                    │
          ├───────────────► extractLevelSet     │
          │                      │             │
          ▼                      ▼             ▼
        Renderer ◄────────── Application ───── Gui
          │
    Shader + Buffer
          │
        OpenGL
```

`analyticReebGraph(Shape)` supplies a separate reference graph for the selected
surface. It does not use the triangle mesh as input. The branched torus is a
procedural genus-one surface with three upper peaks; its critical heights are
approximations validated against sampled level-set connectivity.

## 1. Geometry is data

`Surface.hpp` declares the `Surface` interface. The concrete sphere and torus
classes implement `triangulate()`. A mesh contains:

- positions and outward normals;
- indexed triangles;
- the scalar range (minimum and maximum `y`).

An index identifies a geometric vertex, not merely a copy used for rendering.
Torus indices wrap periodically. The sphere has one vertex per pole. Duplicating
seam or pole vertices without welding them would make the topology algorithms
see artificial disconnections.

No graphics context is needed to generate or inspect a mesh.

## 2. Follow one OpenGL frame

1. `Window` creates a GLFW window and an OpenGL 3.3 core context.
2. `Shader` loads, compiles, and links the GLSL files, reporting errors with their
   source path. `Buffer` allocates a VAO, VBO, and EBO.
3. `Renderer::setSurface()` uploads positions, normals, colors, and triangle
   indices. The mesh is uploaded again only when the geometry or selection changes.
4. `Application::run()` polls events, updates the sweep and controls, and asks the
   renderer to draw each view.
5. The left view uses perspective projection and an orbit camera. The right
   view uses orthographic projection. `glViewport` chooses the target rectangle;
   `glScissor` prevents a panel clear from erasing the other view.
6. ImGui renders the controls, and GLFW swaps the back and front buffers.

### The three buffer objects

| Object | Job in this project |
|---|---|
| VBO | Stores `RenderVertex` data: position, normal, color |
| EBO | Stores triangle vertex indices for the surface |
| VAO | Records attribute layouts and their associated buffers |

The surface uses `glDrawElements(GL_TRIANGLES, ...)`. Dynamic contours use line
segments. Graph edges are thin triangle ribbons; graph nodes are triangle discs.
This avoids relying on implementation-specific wide-line or point rendering.
The graph is genuinely drawn by the OpenGL renderer, not an external chart widget.

### The shaders

`color.vert` applies `mvp * vec4(position, 1)`. Here `mvp` combines projection and
view; model coordinates already equal world coordinates. It passes normal,
color, and scalar height to the fragment shader.

`color.frag` optionally applies diffuse lighting and dims fragments above the
sweep height. Colors live in vertex attributes. The transparent slicing plane
uses alpha blending and disables depth writes while it is drawn.

Changing the camera does not rotate the geometry relative to the scalar field.
Selecting the horizontal torus *does* change the actual surface orientation.

## 3. Understand connectivity before Mapper

`SurfaceMesh::adjacency()` converts triangle edges into vertex-neighbor lists.
Mapper performs a breadth-first search on the subgraph induced by vertices in
each interval. A new search seed creates a new node.

Each original vertex keeps a list of the Mapper nodes that contain it. Those
membership lists produce the graph edges. The geometry used to lay out the graph
does not decide whether two nodes are connected.

For a selected Mapper node, its member IDs are passed to `Renderer::setSurface()`.
Member vertices become gold and the others dim. Triangle color interpolation can
soften the visible boundary: this highlights sampled membership, not an exact
continuous interval preimage.

## 4. Understand a level-set intersection

For each triangle, `extractLevelSet()` classifies its vertices above/below the
plane `y = h`. A crossing usually contributes a segment whose endpoints lie on
two mesh edges. Intersections are indexed by their original edge IDs, allowing
neighboring triangles to share endpoints.

At a level vertex, all intersections use that vertex's identity. Signed heights
very close to zero are snapped with a range-relative tolerance. This matters
because trigonometric samples such as `sin(pi)` are not exactly zero in floating
point. Consistent classification and endpoint identity prevent false fragments.

A disjoint-set merge groups the segments into connected components. At regular
levels of these closed surfaces they form loops. Critical levels can contain
points, self-touching curves, or critical circles: do not interpret those as a
regular slice.

## Ownership and extension points

OpenGL wrappers are non-copyable RAII objects. `Application` declares `Window`
before the renderer and GUI so that the graphics resources are destroyed before
the context. The CPU structures use ordinary values and standard containers.

To add a surface:

1. Implement `Surface::triangulate()` with welded connectivity and valid normals.
2. Add a `Shape` entry, factory branch, and UI choice.
3. Derive its Reeb model and critical heights before adding them to `Graph.cpp`;
   do not assume the existing torus model applies.
4. Add mesh and regular-slice invariants in `tests/TopologyTests.cpp`.

Mapper and the renderer accept the resulting mesh without depending on its
concrete class. Extending to imported meshes will require explicit scalar-field
handling and, for Reeb mode, a general extraction algorithm.

The current GL header uses Linux's exported OpenGL entry points. A Windows port
needs a loader such as GLAD and platform-specific dependency configuration.

## Suggested reading order

1. `Surface.hpp` and `Surface.cpp`: generate a sphere and inspect one triangle.
2. `Buffer.cpp`, then the GLSL files: follow one vertex through the GPU.
3. `Renderer.cpp`: compare perspective and orthographic passes.
4. `LevelSet.cpp`: follow a single plane/triangle intersection.
5. `Graph.cpp`: connect regular level sets with the analytic Reeb examples.
6. `Mapper.cpp`: follow one interval through clustering and overlap edges.

For OpenGL background: [LearnOpenGL: Hello Triangle](https://learnopengl.com/Getting-started/Hello-Triangle)
and [GLFW's quick guide](https://www.glfw.org/docs/latest/quick.html).
