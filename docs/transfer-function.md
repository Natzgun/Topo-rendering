# DVR transfer function

Open **Transfer function...** in CT display controls. Five equally spaced knots
map window-normalized HU to RGB and extinction in mm^-1. Edit each color and
extinction independently; window/level moves the HU positions. Soft tissue,
bone and lung buttons provide exploratory starting points, not validated tissue
classifiers. Reset restores the default curve without changing window/level.

The renderer interpolates the original HU texture before classification through
a 512-entry floating-point 1D texture. The CT slice retains grayscale windowing;
the selected topological field never changes the HU transfer function.

For each segment, opacity is `1 - exp(-extinction * opacityScale * lengthMm)`.
Length includes the physical affine and the actual final partial segment.
Front-to-back composition and early termination remain unchanged.

ROI and scalar-band overlays may introduce nonzero extinction even where the
base curve is transparent, so selected regions remain discoverable. Global
opacity scales these overlays too: zero hides the whole DVR.

## DVR quality

Open **DISPLAY → DVR quality...** to compare these independently enabled defaults:

- **Gradient lighting:** ambient/diffuse/specular local shading. Central HU
  differences and the smooth coverage boundary define normals, transformed by
  the inverse-transpose affine into patient space. Flat regions remain unlit.
  This adds depth cues, not shadows or physically based light transport.
- **Ray jitter:** a deterministic per-pixel phase inside each integration segment
  breaks coherent sampling bands. It can introduce fine grain; no temporal
  accumulation or denoising is performed.
- **Smooth organ boundary:** a separate, trilinearly interpolated occupancy
  texture fades extinction at the organ edge. It is a visual approximation, not
  a corrected segmentation; it may contribute just outside native membership.
  Original ROI codes, scalar filters, graph membership and CT slices stay discrete.

Sampling uses half the smallest physical voxel spacing, or one quarter with
**Fine sampling (slower)**. A 4096-segment cap can enlarge the requested step on
long rays. This is fixed-distance sampling, not TF-adaptive sampling; narrow
transfer features may still be missed. No resampling of the CT or topology is
performed, and smoothing does not recover detail absent between acquired slices.

The comparison controls follow techniques documented in
[3D Slicer volume rendering](https://slicer.readthedocs.io/en/latest/user_guide/modules/volumerendering.html),
not a reproduction of its renderer or presets.

## Basis and scope

Sarton et al., *State-of-the-art in Large-Scale Volume Visualization Beyond
Structured Data*, Computer Graphics Forum 42(3), 2023,
[doi:10.1111/cgf.14857](https://doi.org/10.1111/cgf.14857), §2.1, §3.1.1,
§5.3.2 and Appendix A: post-classification, piecewise-linear transfer functions,
and sample-distance opacity correction. The curve values and UI here are local
design choices, not curves specified by that survey. This change does not add
empty-space traversal, adaptive sampling, preintegration or path tracing.

## Verification

`ctest --test-dir build --output-on-failure` runs the CPU invariants. To include
GPU pixel readback checks, configure with `-DTOPOLOGY_TEST_GPU=ON` and a working
display. These check LUT updates, transparency, unchanged slice appearance,
ROI/band behavior at zero global opacity, isolated quality controls, stationary
jitter and homogeneous opacity under anisotropic step subdivision. For optional
same-data bone comparison images with quality controls off/on:

```bash
./build/transfer_rendering_tests ct-org /path/to/comparison-prefix
```

The output is `comparison-prefix-unlit-hard.ppm` and `comparison-prefix-quality.ppm`.
Both use physical sampling and the same transfer function and camera.
