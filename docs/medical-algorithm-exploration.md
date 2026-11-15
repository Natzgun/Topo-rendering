# Explore tumor-related regions with any medical algorithm

Use **ANALYSIS → Explore…** to select linked regions and navigate their
connections in Mapper, merge tree, split tree, Reeb preview, PL contour tree
and trilinear contour tree. Dataset annotations remain visual guides: they
do not alter the scalar field, graph, native resolution or cached exact tree.

**Regions together** is the new default workflow: start from a CT seed or box,
then replace/add/remove the union of linked original regions. Contour modes
also offer explicit subtree inclusion. **One element** preserves the individual
workflow below, as do graph selection and existing individual picking.
See the [region-first workflow](medical-region-selection.md) (Spanish) for box
depth, undo, stable selection across drawing filters and focus/context.

## Quick path

1. Compute the chosen algorithm on the desired analysis box.
2. Locate the tumor in the CT slice with **Guides…** enabled.
3. **Ctrl-click** its guide to link its connected area on that slice, or
   **Shift-drag** a rectangle including the lesion and surrounding tissue.
4. Open **Explore…**, then select a linked element. **Next match** cycles
   through the visible matches; the list provides direct selection.
5. Close the explorer and use **Selection… → Focus + context / Isolate region**.
   Disable the independent volume guide if it obscures the selection.
6. Reopen **Explore…** to choose a connected element or focus the 2D graph.
   Selection through this explorer preserves the reference CT slice.

## What each selection means

| Algorithm | Selectable region | Connections in Explore… |
|---|---|---|
| Mapper | Cover component's native sample membership; overlaps are allowed | Actual graph neighbors, not a fabricated parent |
| Merge / split tree | Stored arc region or terminal extremal plateau | Actual adjacent tree nodes |
| Reeb preview | Discrete band component, not an exact Reeb graph | Actual band-adjacency neighbors |
| PL contour tree | Native ownership mapped to a visible branch representative | Adjacent visible branch-hierarchy elements |
| Trilinear contour tree | Native ownership mapped to a visible branch representative | Adjacent visible branch-hierarchy elements |

**Right-click the CT slice** in Mapper, merge, split or Reeb preview to list
all memberships at a native sample. A single visible match is selected directly;
multiple matches require a choice, rather than silently inventing a unique owner.
The contour modes retain their existing continuous branch-picking path.

## Limits and display filters

- Blue marks identify sample intersections, not automatic tumor segmentation.
  A selected topological region can extend beyond the anatomical annotation.
- Slice gestures start with one slice, not the whole 3D lesion. In Regions
  together, an explicit inclusive k range extends a rectangle to a 3D box.
  Guided label components remain 2D unless converted to a rectangular box.
- **Show all nodes** removes the discrete graph's drawing-size filter when it
  hides matches or neighbors. It does not recompute the algorithm.
- Connections express graph relationships, not Euclidean distance from a tumor.
- DVR point picking, branch persistence, local/inherited branch transfer functions
  and branch-parent controls remain contour-specific. They are not presented as
  equivalent operations on Mapper or band graphs.
- To compare algorithms, use the same analysis box and scalar field. Structures
  outside the box cannot be recovered by navigating the graph.

## Verification

`trilinear_viewer_smoke` exercises guided region selection in all six modes,
right-click native membership queries and the shared list in the four discrete
modes, overlapping Mapper membership, preservation of the reference slice,
and unchanged native fields and original graph sizes.
