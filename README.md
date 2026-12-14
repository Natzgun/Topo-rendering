# Topology Lab

<img width="1920" height="912" alt="cap5-visor-trilineal" src="https://github.com/user-attachments/assets/d627f0ef-fba6-462f-86b3-b778cb7087cc" />


C++ / OpenGL viewer for surface and CT topology, with linked graphs,
direct volume rendering (DVR), and axial slices.

## Build and run

Requires C++17, CMake 3.20+, OpenGL, GLFW 3, GLM, zlib, OpenSSL Crypto, pkg-config,
Boost headers, and a matching VTK/TTK C++ installation exporting `TTKVTK`.
Dear ImGui is bundled in `vendor/imgui`.
On Fedora, the cache's SHA-256 dependency needs `openssl-devel`.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug
cmake --build build -j 4
./build/topology_lab
```

ParaView is not required. If TTK is installed outside the system prefix, pass
`-DCMAKE_PREFIX_PATH=/path/to/ttk-prefix`. For Linux, one tested dependency set is:

```bash
micromamba create -n topology-ttk -c conda-forge \
  'topologytoolkit=1.3.0=no_paraview*' 'python=3.12' \
  'vtk=9.3.1=osmesa_py312*' 'libboost-devel=1.86' expat eigen
micromamba activate topology-ttk
cmake -S . -B build -DCMAKE_PREFIX_PATH="$CONDA_PREFIX" -DCMAKE_BUILD_TYPE=Debug
```

Shader paths are resolved at build time. Keep `shaders/` available and
reconfigure after moving the project.

### Trilinear research reference

```bash
./build/trilinear_reference --criterion volume --threshold 9 --select 0
./build/trilinear_reference --criterion volume --threshold 9 --max-boxes 0
```

These run an analytical two-peak example: exact contour tree, branch hierarchy,
continuous volume/integral bounds, detail criterion and parent selection.
The second command preserves unresolved branches rather than hiding them.
This is a CPU correctness reference, **not a new viewer mode or a scalable full-CT
preprocessor**. See [delivery boundaries](docs/weber-trilinear-model.md).

The separate event-driven implementation is available as
`./build-core/trilinear_production --ct-dir ct-org` and in the viewer with
`--ct --medical-mode trilinear`. See [production trilinear construction](docs/trilinear-production-tree.md)
for exact lookup, memory limits and cancellation. The [native GPU path](docs/trilinear-gpu.md)
uses the trilinear field for linked selection. Full-CT performance validation is pending.

## Teaching surfaces

The scalar field is `f(x,y,z) = y`, independent of the camera.

| Surface          | Reference graph                                                 |
| ---------------- | --------------------------------------------------------------- |
| Vertical torus   | One cycle with two tails                                        |
| Sphere           | An interval                                                     |
| Horizontal torus | One cycle; parallel edges must remain distinct                  |
| Branched torus   | One cycle with upper branches; critical heights are approximate |
| Twin peaks       | Y-shaped contour tree on a deformed genus-zero sphere           |

Reeb and contour references are predefined, **not general mesh extraction**.
Level-set cuts and Mapper are computed from the mesh. Mapper edges require
shared member vertices; narrow intervals can disconnect the sampled cover.
Overlap is a fraction of interval width, not the full scalar range.

```bash
./build/topology_lab --shape twin-peaks --mode contour
```

## Learn HU before real CT

Choose **HU pockets (volume)** in the same **Example** selector as the tori,
or run `./build/topology_lab --hu-example`. No CT files are needed.

Reveal native voxels with `HU <= t`: **24 HU** shows one region, **40 HU** two,
and **60 HU** their joining bridge. **90 HU** reveals the entire synthetic domain.
The computed merge tree, volume and CT-like slice share the sweep. Click a tree
node to inspect its event and voxel region; **Real CT organs** continues to CT.
These are illustrative intensities, not tissue labels. `--hu-threshold` sets
the starting threshold (19–90) for reproducible renders.

## CT exploration

```bash
./build/topology_lab --ct --ct-dir dataset/LiST --ct-case 8
```

1. Open a case with **Load CT case...**. The viewer looks for `volume-N.nii[.gz]`
   in the dataset root or its `volume/` subdirectory. Matching segmentations are optional.
2. Choose an **Algorithm** and **Compute graph**. The default is the native
   trilinear contour tree. The merge tree, split tree and Reeb graph use TTK.
   Repeating the analysis for the same CT field, box and algorithm can reuse the
   saved graph or tree in the dataset's `.cache/` directory.
3. Click a node in the graph. Its support is yellow in the DVR and axial slice.
   The remaining DVR context appears gray and translucent. The viewer moves the
   axial slice to where the node has the most native samples, using contour
   support when a trilinear critical event lies between voxels. Use the wheel over
   the slice to browse or **Clear selection** to restore the full view.
4. Open **Local transfer function...** to give that node a custom color and
   adjust extinction at the current window's low and high HU values. The setting
   is local to that node for the current graph. **Reference annotations** overlays
   the dataset masks on the axial CT for visual comparison.

**Analysis box...** allows you to specify a smaller rectangular domain if the
native tree is too large to compute for the full CT. Bounds are original voxel
indices with an exclusive end. The full CT is the default and every sample in
the chosen box participates. Labels do not affect the analysis or node selection
in this workflow. Existing explicit CLI options such as `--organ` still support
the annotation-bounded crop for repeatability.

Native trilinear analysis uses the original HU samples and trilinear
interpolation within each cell. **Sample-support hypervolume** determines the
internal hierarchy used to link a critical node to its contour support. It is
an estimate expressed in HU·mm³. The graph still displays the critical values in
HU. TTK displays critical points and selectable superarc-region nodes using its
segmentation output. These selections describe topological features of the
chosen field and domain. Anatomical identification remains a separate analysis.

## Verify

```bash
ctest --test-dir build --output-on-failure
./build/topology_lab --smoke-test
./build/medical_tests ct-org
```

Rendering requires a display and driver, even for hidden windows. For CPU-only
tests, configure with `-DTOPOLOGY_BUILD_VIEWER=OFF`. Use `--frames N` and
`--screenshot output.ppm` for reproducible renders; `--help` lists CLI options.

### GPU tests on Intel/NVIDIA laptops

Enable the real rendering tests explicitly:

```bash
cmake -S . -B build -DTOPOLOGY_TEST_GPU=ON
cmake --build build -j 4
```

Check `glxinfo -B` for the active renderer. On PRIME systems, select NVIDIA for
the test process and its child viewers, without changing the desktop default:

```bash
env __NV_PRIME_RENDER_OFFLOAD=1 __GLX_VENDOR_LIBRARY_NAME=nvidia \
  glxinfo -B
env __NV_PRIME_RENDER_OFFLOAD=1 __GLX_VENDOR_LIBRARY_NAME=nvidia \
  ctest --test-dir build --output-on-failure \
  -R '^(region_rendering|hybrid_rendering|transfer_rendering|trilinear_viewer_smoke)$'
```

On Intel RPL-P with Mesa 26.2.2, rendering tests timed out after 120 seconds;
a debugger located the delay in `glLinkProgram` / Mesa's NIR optimizer,
before any GPU query.
The pre-refactor shader and linker path reproduce the delay; it is not a
uniform-cache regression. The four rendering tests pass on the RTX 4060.
This validates NVIDIA execution, **not** resolution of the Intel/Mesa delay.
Keep the rendering assertions and timeouts; investigate the active driver
instead of treating a timeout as a passing test.

The viewer reads NIfTI scans in memory. When annotations are present, loading
checks that their dimensions and affine match the CT. The
[trilinear research model](docs/weber-trilinear-model.md) describes the technical
scope and validation boundaries.

Dataset: [CT-ORG, Rister et al.](https://doi.org/10.7937/tcia.2019.tt7f4v7o).
DVR design adapted from the sibling `topology-medical-image` project;
[medical volume-rendering background](https://pmc.ncbi.nlm.nih.gov/articles/PMC3138940/).

# Install TKK/VTK and compile the project

```shell
sudo dnf install vtk-devel

git clone --depth 1 --branch 1.4.0 \
  https://github.com/topology-tool-kit/ttk.git "$HOME/DEV/ttk-1.4.0"

cmake --fresh -S . -B build \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$HOME/.local/opt/ttk-1.4.0" \
  -DCMAKE_BUILD_RPATH="$HOME/.local/opt/ttk-1.4.0/lib;$HOME/.local/opt/ttk-1.4.0/lib/ttk" \
  -DCMAKE_FIND_PACKAGE_PREFER_CONFIG=ON \
  "-DCMAKE_IGNORE_PATH=/usr/lib64/cmake/ZLIB;/lib64/cmake/ZLIB;/usr/lib64/cmake/PNG;/lib64/cmake/PNG""


cmake --build build --target topology_lab --parallel 4

prime-run ./build/topology_lab --ct --ct-dir dataset/LiST --ct-case 1 \
  --field hu --medical-mode trilinear --organ 2
```
