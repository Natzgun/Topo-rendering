# Locate tree nodes from a tumor guide

**Ctrl + left-click a visible segmentation on the CT slice** to mark the
corresponding nodes and branches in blue, while retaining the rest of the tree.

## Use it

1. Load the CT and compute its graph/tree if still in preview mode.
2. Open **Guides…**, enable **Show dataset segmentations** and **CT slice**,
   and leave the tumor label visible with nonzero guide opacity.
3. Close the popup and **Ctrl + left-click inside the tumor's colored area**.
4. Inspect the blue contour on the slice and blue nodes/branches in the graph.
   The caption reports the label, native sample count, source slice and linked
   visible owners.
5. Use **Guides… → Clear slice region** to remove the marks.

The gesture selects the four-connected area of that dataset label **on the
current slice**, within the current analysis crop. It excludes holes, adjacent
different labels, and disconnected areas sharing the same label. It does not
select the entire 3D lesion or include other slices.

## Explore without losing context

- Clicking another valid guide replaces the previous linked area.
- Background or hidden-label clicks keep the previous area and show a message.
- Changing slices retains the graph marks and reports their original slice;
  the contour is drawn only when that slice is displayed again.
- **Shift + drag** still links a rectangle and replaces the guided selection.
- Ordinary graph selection and transfer editing remain independent of these
  blue marks. No CT values, segmentation labels or topology are modified.

For PL and trilinear trees, the link uses native-sample ownership. Grouped
branches mark their current visible representative, so changing display detail
updates the marks without changing which samples were selected. Other graph
modes use their existing sample memberships. If no match is visible, check the
graph's display filters or show more branches.

## Verification

`guided_slice_region_invariants` checks connected components, holes, disconnected
same-label regions, diagonal contacts, multi-owner linking and unchanged labels.
`trilinear_viewer_smoke` enables the guides through the actual popup and performs
Ctrl-clicks on a synthetic tumor in all six medical graph modes. It also checks
that hidden guides/background do not replace a valid selection.

The rendering implementation and its controls are described in
[Hybrid mesh–volume rendering](hybrid-rendering.md).
