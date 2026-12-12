#!/usr/bin/env python3
"""Analysis fields for the contour tree (WP2 of docs/plan-implementacion.md).

    denoise.py --ct ct.nii.gz --method raw|gauss|median|tgv|bm4d [--sigma-mm 1.0] [--median-size 3] [--tgv-weight 1.0]
               [--iterations 500] [--bm4d-factor 1.0] [--quantize 0|0.25|1] --out field.nii.gz

median is the 3D median of a cube of --median-size voxels per side: it removes outliers and keeps
straight edges, and it only returns HU values already present in the CT.

tgv (second-order Total Generalized Variation on the GPU) is the edge-preserving method;
bm4d is kept on stand-by (CPU only, ~10 min per CT).

The output keeps the input header (affine bit for bit) and stores float32.
A manifest <out stem>.json records the method, parameters, noise estimates,
hashes, time, peak memory and package versions.
"""
import argparse
import hashlib
import json
import pathlib
import platform
import resource
import sys
import time

import nibabel as nib
import numpy as np
from scipy import ndimage

SOFT_TISSUE_HU = (-200.0, 200.0)


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def spacing_from_affine(affine, shear_tolerance=1e-3):
    """Spacing per voxel axis (column norms). Rejects noticeable shear."""
    columns = np.asarray(affine, float)[:3, :3]
    spacing = np.linalg.norm(columns, axis=0)
    if np.any(spacing <= 0):
        raise ValueError("singular affine")
    unit = columns / spacing
    gram = unit.T @ unit
    if np.max(np.abs(gram - np.eye(3))) > shear_tolerance:
        raise ValueError("affine has shear; refusing to approximate a physical Gaussian")
    return spacing


def gaussian(volume, sigma_mm, spacing):
    """Gaussian of physical width sigma_mm (per axis sigma = sigma_mm / spacing)."""
    sigma = float(sigma_mm) / np.asarray(spacing, float)
    return ndimage.gaussian_filter(np.asarray(volume, np.float32), sigma=sigma, mode="nearest", truncate=4.0)


def median(volume, size):
    """3D median over a cube of `size` voxels per side (odd, positive); borders repeat the nearest voxel."""
    if size < 1 or size % 2 == 0:
        raise ValueError(f"the median window must be an odd positive number of voxels, got {size}")
    return ndimage.median_filter(np.asarray(volume, np.float32), size=int(size), mode="nearest")


def estimate_noise(volume, window=SOFT_TISSUE_HU):
    """Robust noise estimate in soft tissue: 1.4826 * MAD(neighbour differences) / sqrt(2).

    Only pairs with both samples inside the window contribute (air is excluded).
    CT noise is correlated and non-stationary: this is an estimate, not the truth.
    """
    volume = np.asarray(volume, np.float32)
    inside = (volume >= window[0]) & (volume <= window[1])
    per_axis = {}
    for axis, name in enumerate("xyz"):
        a = [slice(None)] * 3
        b = [slice(None)] * 3
        a[axis], b[axis] = slice(0, -1), slice(1, None)
        both = inside[tuple(a)] & inside[tuple(b)]
        differences = (volume[tuple(b)] - volume[tuple(a)])[both]
        if differences.size < 100:
            per_axis[name] = None
            continue
        mad = np.median(np.abs(differences - np.median(differences)))
        per_axis[name] = float(1.4826 * mad / np.sqrt(2.0))
    valid = [v for v in per_axis.values() if v]
    return {"window_hu": list(window), "per_axis": per_axis, "sigma_hat": min(valid) if valid else None}


def by_slabs(volume, filter_block, slab=48, overlap=12):
    """Apply filter_block to z slabs with `overlap` context slices on each side.

    Only each slab's core is kept, so a filter whose support is narrower than the
    overlap gives the same result as on the whole volume, with bounded memory.
    """
    volume = np.asarray(volume, np.float32)
    out = np.empty_like(volume)
    depth = volume.shape[2]
    for start in range(0, depth, slab):
        end = min(start + slab, depth)
        low, high = max(0, start - overlap), min(depth, end + overlap)
        out[:, :, start:end] = filter_block(volume[:, :, low:high])[:, :, start - low:end - low]
    return out


TGV_BYTES_PER_VOXEL = 140  # 22 float32 state arrays plus temporaries, measured on the RTX 4060.


def tgv_slab_slices(shape, budget_bytes=2.5e9, overlap=16):
    """Slab depth for TGV from the grid alone (deterministic): ~2.5 GB of GPU state."""
    plane = int(shape[0]) * int(shape[1])
    slices = int(budget_bytes // (plane * TGV_BYTES_PER_VOXEL)) - 2 * overlap
    return int(min(128, max(2 * overlap, slices)))


def bm4d_filter(volume, sigma, slab=48, overlap=12):
    """BM4D by z slabs: the whole-CT call needs > 20 GB (OOM on a 311x311x431 CT)."""
    import bm4d  # Imported lazily: proprietary binary, non-commercial licence.

    return by_slabs(volume, lambda block: np.asarray(bm4d.bm4d(block, sigma_psd=float(sigma)), np.float32),
                    slab, overlap)


def quantize(values, step):
    if not step:
        return values
    return (np.round(np.asarray(values, np.float64) / step) * step).astype(np.float32)


def versions():
    import scipy

    result = {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
              "nibabel": nib.__version__}
    try:
        from importlib.metadata import version

        result["bm4d"] = version("bm4d")
    except Exception:  # pragma: no cover - optional dependency
        result["bm4d"] = None
    try:
        import torch

        result["torch"] = torch.__version__
        result["cuda_device"] = torch.cuda.get_device_name(0) if torch.cuda.is_available() else None
    except Exception:  # pragma: no cover - optional dependency
        result["torch"] = None
    return result


def manifest_path(out):
    out = pathlib.Path(out)
    stem = out.name[: -len(".nii.gz")] if out.name.endswith(".nii.gz") else out.stem
    return out.with_name(stem + ".json")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--ct", required=True, type=pathlib.Path)
    parser.add_argument("--method", required=True, choices=("raw", "gauss", "median", "tgv", "bm4d"))
    parser.add_argument("--tgv-weight", type=float, default=1.0, help="alpha1 = weight * sigma_hat; alpha0 = 2 alpha1")
    parser.add_argument("--iterations", type=int, default=500, help="TGV primal-dual iterations")
    parser.add_argument("--sigma-mm", type=float, default=1.0)
    parser.add_argument("--median-size", type=int, default=3, help="voxels per side of the median cube (odd)")
    parser.add_argument("--bm4d-factor", type=float, default=1.0)
    parser.add_argument("--quantize", type=float, default=0.0, choices=(0.0, 0.25, 1.0))
    parser.add_argument("--out", required=True, type=pathlib.Path)
    args = parser.parse_args(argv)

    started = time.perf_counter()
    image = nib.load(args.ct)
    volume = np.asarray(image.dataobj, dtype=np.float32)
    if volume.ndim != 3:
        raise ValueError("expected a 3D CT")
    spacing = spacing_from_affine(image.affine)
    noise_input = estimate_noise(volume)
    parameters = {"quantize": args.quantize, "spacing_mm": [float(s) for s in spacing]}
    if args.method == "raw":
        field = volume
    elif args.method == "gauss":
        parameters["sigma_mm"] = args.sigma_mm
        parameters["sigma_voxels"] = [float(args.sigma_mm / s) for s in spacing]
        field = gaussian(volume, args.sigma_mm, spacing)
    elif args.method == "median":
        parameters["median_size_voxels"] = args.median_size
        parameters["median_size_mm"] = [float(args.median_size * s) for s in spacing]
        field = median(volume, args.median_size)
    elif args.method == "tgv":
        import tgv  # PyTorch; imported lazily so raw/gauss work without it.

        if not noise_input["sigma_hat"]:
            raise ValueError("cannot estimate the noise level for TGV")
        alpha1 = args.tgv_weight * noise_input["sigma_hat"]
        # Always fixed z slabs: bounded GPU memory and the same result on every machine.
        slab = tgv_slab_slices(volume.shape)
        parameters.update({"tgv_weight": args.tgv_weight, "alpha1": alpha1, "alpha0": 2 * alpha1,
                           "iterations": args.iterations, "device": tgv.device().type,
                           "slabs": {"slices": slab, "overlap": 16}})
        field = tgv.tgv_denoise_slabs(volume, alpha1, spacing, args.iterations, slab=slab, overlap=16)
    else:
        if not noise_input["sigma_hat"]:
            raise ValueError("cannot estimate the noise level for BM4D")
        parameters["bm4d_factor"] = args.bm4d_factor
        parameters["bm4d_sigma"] = args.bm4d_factor * noise_input["sigma_hat"]
        parameters["slabs"] = {"slices": 48, "overlap": 12}
        field = bm4d_filter(volume, parameters["bm4d_sigma"])
    field = quantize(field, args.quantize).astype(np.float32)

    header = image.header.copy()
    header.set_data_dtype(np.float32)
    header.set_slope_inter(1.0, 0.0)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    nib.save(nib.Nifti1Image(field, None, header=header), args.out)

    manifest = {
        "method": args.method,
        "parameters": parameters,
        "input": str(args.ct),
        "output": str(args.out),
        "noise_input": noise_input,
        "noise_output": estimate_noise(field),
        "sha256_input": sha256(args.ct),
        "sha256_output": sha256(args.out),
        "seconds": time.perf_counter() - started,
        "peak_rss_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0,
        "versions": versions(),
        "command": [sys.argv[0], *(argv if argv is not None else sys.argv[1:])],
    }
    manifest_path(args.out).write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


if __name__ == "__main__":
    main()
