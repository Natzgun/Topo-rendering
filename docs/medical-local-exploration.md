# Local CT exploration

For joint selection from a CT seed or 3D box, see
[Regions together](medical-region-selection.md) (Spanish). The individual-node/
branch workflow is still available as **One element**; no smoothing is applied.

For the shared CT-to-graph workflow in **all six medical algorithms**, see
[Explore tumor-related regions](medical-algorithm-exploration.md). The details
below describe the additional native-trilinear construction and branch controls.

Interactive trilinear mode starts with **CT preview only**: the native volume and
slices appear after loading/cropping, without constructing a contour tree. Adjust
the domain, press **Preview domain**, inspect the CT, then press **Compute tree**.
The preview remains interactive while exact topology is computed on a worker.
**Cancel** stops topology construction without hiding the CT; you can then change
the domain or retry. A failed computation also leaves the preview visible.

Use `--ct-analyze` to start the tree automatically after loading the preview.
Hidden `--frames N` runs retain automatic analysis for reproducible graph tests;
add `--ct-preview` to capture the CT without topology. Preview and analysis use
the same native rectangular field, not a coarse/downsampled approximation.

After the tree appears, persistence, native support estimates, selection and
branch transfer functions are available immediately. Continuous volume and
hypervolume bounds are not computed at startup. In **Branches**, press
**Compute continuous bounds (optional)** to request them on another worker;
their detail criteria remain disabled until results arrive. These are conservative
bounds with explicit unresolved volume, not exact completed volume integrals.
`--ct-continuous-measures` requests this optional stage for scripted runs.
Changing the domain discards late bounds from the previous tree. An optional job
already running finishes with its captured source; it does not block CT rendering.

The default LiST analysis box encloses liver and tumor together. For a local
tumor box, choose **ROI organ: Tumor**, open **Domain / ROI...**, uncheck
**Include liver + tumor**, and choose a physical margin under **Region: Organ box**.
The command-line equivalent is `--organ 2 --roi-selected-label --roi-margin-mm 5`.
This encloses all tumor labels; it does not select a single lesion automatically.

For a particular lesion, choose **Region: Custom box** and enter original CT
sample indices: the first sample is included, the end is excluded. Every axis
must contain at least two samples. Custom bounds replace the organ margin;
**Region: Full CT** analyzes the entire acquisition. The box is shared across medical algorithms.

The ROI menu shows only the active region's controls. Cache actions and explanations
are under **Cache** and **ROI help**; method details are under **Method...**. Scene
labels stay underneath menus and tooltips, including when they cover the graph.

Every sample inside participates, including unlabeled surrounding tissue. There
is no resampling or change to HU or patient coordinates. A smaller box changes
the domain and can change connectivity at its boundary: its tree describes the
local box, not the full CT. A physical margin is context, not a clinical margin.

## Dataset guides and CT-to-tree navigation

Open **Guides...** in DISPLAY and enable **Show dataset segmentations** to see
the supplied labels on the CT slice, the volume, or both. Each structure has its
own visibility and color; **Guide opacity** controls the overlay. LiST liver and
tumor labels are separate (teal and pink by default). This is a display-only
texture: toggling it does not change native HU, the rectangular analysis domain,
tree construction, branch ownership, transfer functions, picking, or the cache.
Deep structures can remain occluded in the volume; inspect the CT slice for a
direct label reference. Only labels inside the current analysis box are shown.

After computing a graph, **Shift + left-drag** on the CT slice selects a rectangle
on that one native slice. Blue nodes and edges mark matches; the other branches
remain visible. The caption reports the selection's slice and visible match
count. **Guides... > Clear slice region** removes it; Escape cancels a drag.
Wheel scrolling changes the viewed slice without changing the saved rectangle.

For PL/trilinear trees, matches use existing native-sample branch ownership.
Both endpoints of matching displayed branches are marked; endpoints themselves
need not lie inside the rectangle. Grouped branches mark their current visible
ancestor. For Mapper and discrete graphs, nodes match if their member samples
intersect the rectangle (Mapper samples may belong to multiple nodes). Drawing
filters still apply. This is not a continuous overlap query or a claim that
an anatomical label corresponds to exactly one topological branch. Changing the
analysis domain or recomputing clears the rectangle.

## Showing all branches

**Show all branches** resets the detail threshold; it does not rebuild the tree or
modify HU. All graph nodes and edges remain available. Graph geometry is streamed
in small batches into reused GPU storage, with circular node markers generated
on the GPU instead of expanding each marker into 72 CPU vertices. This avoids a
single multi-gigabyte graph upload; it is not a whole-process memory bound. Very
dense trees can still be slow or difficult to read at full detail.

If the viewer closes after construction, the completed tree can still be reused
from cache: reopen the same dataset and analysis box, then press **Compute tree**.
Do not use **Rebuild tree (ignore cache)** unless you want to reconstruct it.

### Selecting a trilinear branch

Selecting from the list or graph enables ownership-dependent volume rendering.
The GPU follows the branch decomposition (Weber, Section V), not the contour
tree's arbitrarily rooted node chain. Native HU and the cached exact tree are
unchanged. Saddle comparisons use certified float enclosures; ambiguous samples
remain explicitly uncertified, and point queries retain their exact CPU fallback.

Bright magenta pixels in the 3D view are uncertainty diagnostics, not tumor
labels. One uncertified sample stops its entire viewing ray, so their pixel
count is not a count of affected voxels. If separately enclosed endpoint heights
overlap, the monotone lookup compares certified derivative bounds instead,
cancelling shared terms before rounding. Equal native endpoints give an exact
zero on the current face or edge, even when the whole cell is not constant.
Bounded integer HU differences are also exactly representable; other inputs
retain outward rounding. This uses no tolerance or guessed branch. Genuine
unresolved comparisons still remain visible.

GPUs exposing `GL_ARB_gpu_shader_fp64` also refine unresolved predicates with
outward-rounded double intervals. Saddle heights use an exactly certified
residual in the existing branch records, not a rounded replacement of the
critical value. GPUs without that extension keep the certified float path and
exact CPU point-query fallback; neither path silently assigns uncertain samples.

For the LiST tumor box with a 5 mm margin, the saved tree has 667,653 nodes and
376,654 branches. Its node index reaches depth 75,387, but its branch hierarchy
only reaches depth 15. The renderer stores one native branch ID per voxel and
does not upload separate contour-node/arc lookup tables.

To exercise selection on this cached domain without rebuilding:

```sh
prime-run ./build/topology_lab --ct --ct-dir dataset/LiST \
  --medical-mode trilinear --organ 2 --roi-selected-label --roi-margin-mm 5 \
  --select-node 0 --frames 3
```

This checks startup selection; it is not a frame-rate benchmark or a guarantee
against every driver fault. A new NVIDIA Xid should be investigated with its
timestamp and reproduction, not assumed to mean insufficient VRAM.
