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
Front-to-back composition and early termination remain unchanged. Sampling is
still bounded to 1024 steps; narrow transfer features can be undersampled.

ROI and scalar-band overlays may introduce nonzero extinction even where the
base curve is transparent, so selected regions remain discoverable. Global
opacity scales these overlays too: zero hides the whole DVR.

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
display. These check LUT updates, transparency, unchanged slice appearance and
ROI/band behavior at zero global opacity.
