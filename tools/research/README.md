# Research pipeline (P1–P3)

This folder holds the batch experiments of `docs/plan-implementacion.md`. The C++ side is
`build/topology_eval`, which builds discrete 6-connected merge trees on the CPU. The Python side
produces the analysis fields, runs the cases, writes the figures and computes the statistics.

## Environment

```sh
micromamba create -f tools/research/environment.yml   # Python 3.12, nibabel, scipy, pandas, matplotlib, bm4d
micromamba run -n topology-research python -m pytest -q tools/research/tests
```

- The system Python (3.14) has neither `nibabel` nor `bm4d`.
- `ctest` runs the Python tests (`research_pipeline_python`) when the environment exists.
- **BM4D licence:** the `bm4d` package ships a closed binary library that is free for
  non-commercial use only. It is not redistributed here. Cite Maggioni et al. 2013 and check the
  licence before publishing derived data.

## Dataset: what was checked by hand (WP1)

Checked on 2026-11-23 in `dataset/Totalsegmentator_dataset_small_v201`.

- **Version and size:** TotalSegmentator **v2.0.1, small subset**: 102 cases (`s0011` … `s1429`).
- **Layout:** `<id>/ct.nii.gz` plus `<id>/segmentations/<name>.nii.gz`, with one binary mask per
  structure. There are 117 masks per case, including the v2 names (`heart`, the lung lobes,
  `rib_left_1..12`, `vertebrae_C1..S1`, `autochthon_*`, …).
- **CT:** int16, slope 1. Every case is resampled to **1.5 mm isotropic**, with a diagonal sform.
- **Masks:** uint8 0/1 on exactly the same grid; the dimensions and the sform are identical.
- **Units:** **`xyzt_units` = 0 (unspecified)** in both the CT and the masks. The C++ loaders
  only accept this through an explicit opt-in (`assumeUnspecifiedMm`). `topology_eval --case`
  enables it and records `"units_assumed_mm": true` in `run.json`.
- **`meta.csv`:** `;`-separated, UTF-8 with a BOM. Columns: `image_id; age; gender; institute;
  study_type; split; manufacturer; scanner_model; kvp; pathology; pathology_location`.
- **Official split:** `train` 98 / `val` 4; there is **no test split**. We therefore use our own
  split, fixed a priori (below).
- **Phase and study type:** `study_type` mixes plain CT and CT angiography (`ct angiography
  thorax-abdomen-pelvis`). The contrast phase is not recorded otherwise, but aortic HU in the
  results reveals it.
- **Mask overlaps:** masks are not exclusive. For example, in `s0011` the heart and the inferior
  vena cava share 803 voxels. Overlaps are reported, not resolved (`topology_eval --list`,
  `run.json`).
- **Licence:** TotalSegmentator data is CC BY 4.0 (Wasserthal et al. 2023). The labels were
  produced with model assistance and expert review, so they are a reference, not ground truth.

## Structures

`structures.json` lists 25 structures in five groups: compact, vessel, thin, bone and lung.
Polarity is **not** written by hand. `topology_eval` computes it per field and per case from the
sign of the core median minus the median of a 3-voxel outer shell. The lung lobes and the
trachea come out with polarity −1.

## Development / test split

`make_split.py` produces `cases-dev.txt`, `cases-test.txt` and `split.json`. The rule was fixed
before looking at any result:

1. `study_type` covers thorax and abdomen (or is `polytrauma` or `whole body`);
2. at least 80 % of the 25 structures have a non-empty mask;
3. the eligible IDs are sorted, then shuffled with seed 20261123; the first 10 go to development
   and the next 40 to test.

59 cases were eligible. Each image ID is treated as one patient, because the dataset has no
patient key.

## Commands

```sh
# Inspect one case (voxels, core median, shell median, polarity, overlaps)
build/topology_eval --list --case dataset/Totalsegmentator_dataset_small_v201/s0011 \
    --structures liver,spleen,kidney_left

# Development: all candidate fields, then freeze the parameters
micromamba run -n topology-research python tools/research/run_eval.py \
    --cases tools/research/cases-dev.txt --fields raw,gauss0.5,gauss1,gauss2,bm4d1,bm4d1.5 --run-id dev-v1
micromamba run -n topology-research python tools/research/select_params.py --run results/dev-v1
micromamba run -n topology-research python tools/research/figures.py --run results/dev-v1

# Test: only raw plus the frozen fields (params-frozen.json, field list)
micromamba run -n topology-research python tools/research/run_eval.py \
    --cases tools/research/cases-test.txt --fields "$(python3 -c 'import json;print(",".join(json.load(open("tools/research/params-frozen.json"))["fields"]))')" \
    --run-id test-v1
micromamba run -n topology-research python tools/research/figures.py --run results/test-v1
```

- `run_eval.py` resumes interrupted runs: it skips any case/field pair that already has
  `run.json`.
- `--existing-only bm4d` evaluates BM4D only where its field is already cached. Cases without a
  cached field are skipped and nothing is generated.

### Edge-preserving field: TGV on the GPU (main method)

`denoise.py --method tgv --tgv-weight c` runs second-order TGV (`tgv.py`) on the NVIDIA GPU.
It uses α₁ = c·σ̂, α₀ = 2α₁ and 500 Chambolle–Pock iterations, and takes ~97 s on a 24 M-voxel CT.
In `run_eval.py` the field specs are `tgv0.5`, `tgv1` and `tgv2`. Launch runs through `prime-run`
and cap the CPU at 12 of the 16 cores:

```sh
prime-run taskset -c 0-11 nice -n 5 micromamba run -n topology-research python tools/research/run_eval.py \
    --cases tools/research/cases-dev.txt --fields tgv0.5,tgv1,tgv2 --run-id dev-v1 --jobs 1 --threads 8
```

### Computing the remaining BM4D fields later (stand-by)

BM4D runs on the CPU only (closed binary, about 13 threads, ~8–10 min per CT and factor). It
ignores `OMP_NUM_THREADS`, and it overheated this laptop, so cap it with `taskset` and low
priority. Fields are cached, so you can stop and restart whenever you like:

```sh
# 1) Generate BM4D fields only (here: dev cases, factor 1; add bm4d1.5 if wanted)
for id in $(cat tools/research/cases-dev.txt); do
  ct=dataset/Totalsegmentator_dataset_small_v201/$id/ct.nii.gz
  out=dataset/derived/$id/field-bm4d1.nii.gz
  [ -f "${out%.nii.gz}.json" ] || taskset -c 0-5 nice -n 15 micromamba run -n topology-research \
      python tools/research/denoise.py --ct "$ct" --method bm4d --bm4d-factor 1 --out "$out"
done
# 2) Evaluate them into the same run (finished pairs are skipped) and redo the figures
taskset -c 0-5 nice -n 10 micromamba run -n topology-research python tools/research/run_eval.py \
    --cases tools/research/cases-dev.txt --fields bm4d1 --existing-only bm4d --run-id dev-v1 --jobs 1 --threads 3
micromamba run -n topology-research python tools/research/select_params.py --run results/dev-v1
micromamba run -n topology-research python tools/research/figures.py --run results/dev-v1
```

`select_params.py` freezes a family only when it covers every development patient. Partial
BM4D coverage is reported as `pending` in `params-frozen.json`; it is never compared against
Gaussian fields computed on other patients.
- Fields are cached in `dataset/derived/<id>/field-<spec>.nii.gz`, together with their manifest.
  A field is regenerated when the manifest's input hash no longer matches the CT.
- **BM4D** runs in z slabs (48 slices with 12 slices of overlap). A whole 311×311×431 CT needed
  more than 20 GB and was killed by the OOM killer. The slab size is recorded in the manifest.
- **`z` uses σ̂ of the raw CT for every field**, so `z` is expressed in units of the
  acquisition noise. Each manifest also records σ̂ of its own field.

## Qualitative cases (WP6)

```sh
micromamba run -n topology-research python tools/research/qualitative.py --run-id qual-v1
```

- `qualitative-cases.json` lists 4 development cases: thorax (lung lobes and a rib), abdomen
  (kidney, liver and spleen), a lesion (renal cyst) and an expected failure (pancreas).
- For each case, `topology_eval --export-masks` writes the masks of the Dice ceiling, the best
  single subtree and the oracle connected threshold.
- `qualitative.py` draws them over the axial and coronal slices of largest reference area,
  zoomed to the structure, and writes a PDF plus a JSON manifest.
- DVR captures come from the viewer, run on the NVIDIA GPU with `prime-run build/topology_lab …`.
  Mesa on the Intel iGPU exhausts memory compiling the DVR shader.

## Outputs (`results/<run-id>/`)

| File | Content |
|---|---|
| `structures.csv` | Case, field, structure, group, polarity, criterion, M, τ, blocks, Dice ceiling, `k*`, best single subtree, oracle connected threshold, status |
| `pairs.csv` | Per pair: medians, bulk coherence, bulk pass `pass`, `s`, `z` (primary), the plan's first-contact `pass_first` / `s_first` / `z_first` (secondary), AP and lateral projection overlap, which structure is in front, candidate flag, and the ceilings and leaks at M = 64 per criterion |
| `discovery.csv` | recall@k of the suggested branches (ranked by volume or persistence) against random branches |
| `fields.csv` | Maxima and saddles per field and polarity |
| `timings.csv`, `cases/*/*/run.json` | Identity (commit, hashes, σ̂), times and peak RAM |
| `figures/F1..F5.pdf`, `stats.csv`, `summary.md` | Figures and paired bootstrap statistics |
