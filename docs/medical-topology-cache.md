# Reuse computed medical topology

All six medical viewer modes now reuse persistent topology results. Switching
back to the same analysis avoids running the corresponding topology constructor.
The original CT is already retained in RAM while the medical view is open.

## Quick path

1. Compute a graph normally.
2. Switch algorithms, then return to the same algorithm, domain and parameters.
3. Open **Domain / ROI... → Cache**. A reusable result reports **Analysis cache:
   hit** (or **Tree cache: hit** for trilinear).
4. Use **Rebuild analysis (ignore cache)** to force fresh computation.
   Trilinear retains its **Rebuild tree (ignore cache)** action.

Recompute/Apply domain use the cache by default. Display filters, selections,
camera and transfer-function edits are not algorithm parameters.

## What is stored

| Mode | Stored result | Directory under the dataset |
|---|---|---|
| Mapper, merge, split, band preview | Graph, scalar metadata and native memberships | `.cache/medical-v1/` |
| Contour PL | Above plus native ownership, continuous PL lookup data and branch hierarchy | `.cache/medical-v1/` |
| Contour trilinear | Existing exact tree cache, unchanged | `.cache/trilinear-v1/` |

The discrete/PL key uses SHA-256 of the scalar samples, mask, dimensions, crop
offset, patient affine, scalar range, field and algorithm. Mapper also keys
intervals/overlap; band preview keys intervals. Irrelevant band parameters do not
invalidate merge/split/PL. Schema and native representation identifiers participate
in the key; bump the schema when algorithms or ownership/serialization change.

Labels and display-only context are not serialized. If labels change the chosen
ROI, the resulting domain identity changes. Restored memberships use indices of
the current crop, not pointers into a previous volume.

## Safety and boundaries

- Files have a version, source digest and payload checksum. Rejected, truncated or
  corrupt entries are recomputed; a cache write failure does not lose the result.
- Writes use unique temporary files in the same directory and atomic rename.
  Concurrent writers do not publish partially written results.
- Before allocating, readers bound lengths by available bytes and a cumulative
  4 GiB container-allocation budget; files are limited to 8 GiB. These are cache
  safety limits, not a bound on total application memory. Larger results still
  compute but may not be reusable from this cache.
- Cached PL graphs, ownership IDs, lookup indices and branch references are
  validated before use.
- No automatic eviction is implemented. Large graph memberships can consume
  substantial disk space; the cache is derived data and can be removed while the
  viewer is closed. Do not remove the source CT/labels.

This does **not** eliminate initial NIfTI reading, crop creation, hashing,
deserialization, layout or GPU uploads. Trilinear exploration measures/hierarchy
are still derived after its tree loads; optional continuous bounds are not cached.
UI transfer edits/selections are not persisted by this feature.

## Verification and rollback

```sh
cmake -S . -B build
cmake --build build --target medical_cache_tests topology_lab -j 3
ctest --test-dir build --output-on-failure \
  -R '^(medical_cache_invariants|trilinear_cache_invariants|medical_invariants|contour_invariants|branch_invariants|volume_roi_invariants)$'
# When GPU tests are enabled, exercise cold/warm caches in real viewer processes.
# On this hybrid-GPU machine, prime-run avoids the default driver's timeout.
cmake --build build --target medical_ui_tests -j 3
prime-run ctest --test-dir build --output-on-failure -R '^trilinear_viewer_smoke$'
```

`medical_cache_invariants` covers both fields in all five discrete/PL modes,
exact round trips including continuous PL samples and branches, parameter/domain
invalidation, forced rebuild, disabled/unwritable persistence, corruption/version/
source/length rejection and concurrent publication.

Verification on this checkout: the six core tests passed, and the extended
`trilinear_viewer_smoke` passed with `prime-run`, including independent cold/warm
viewer launches for all five added cache modes with HU/height/full-domain inputs.
The default-driver smoke attempt timed out during the initial CT-only preview,
before any topology cache was used. No real-dataset speedup benchmark was performed.

Rollback boundary: remove `MedicalTopologyCache.hpp/.cpp` and its test/CMake
entries; restore direct constructors in `MedicalView::request` and the
trilinear-only Cache panel. The existing trilinear cache and medical algorithms
remain independent. Preserve unrelated work in the shared viewer files.
