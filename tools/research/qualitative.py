#!/usr/bin/env python3
"""Qualitative cases (WP6): slice figures from topology masks, regenerated with one command.

    qualitative.py --cases tools/research/qualitative-cases.json --run-id qual-v1

For every case, topology_eval exports the masks of the Dice ceiling, the best single
subtree and the oracle connected threshold (--export-masks). Each structure is drawn on
the axial and coronal slices of largest reference area, with contours: reference (white),
ceiling (blue), best subtree (blue, dashed), oracle threshold (orange). Every PDF has a
JSON manifest with case, field, criterion, M, slices and Dice values.
"""
import argparse
import json
import pathlib
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import nibabel as nib  # noqa: E402
import numpy as np  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import run_eval  # noqa: E402

# Dark-mode slots of the validated palette (the CT is a dark surface).
OVERLAYS = {"ceiling": ("#3987e5", "-"), "subtree": ("#3987e5", "--"), "oracle": ("#d95926", "-")}
REFERENCE = "#f0efec"
WINDOWS = {1: (40, 400), -1: (-600, 1500)}  # (level, width): soft tissue / lung.


def best_slice(mask, axis):
    """Slice with the largest reference area; the central one among ties; middle if empty."""
    area = np.asarray(mask, bool).sum(axis=tuple(a for a in range(3) if a != axis))
    if not area.any():
        return mask.shape[axis] // 2
    ties = np.flatnonzero(area == area.max())
    return int(ties[(len(ties) - 1) // 2])  # Lower central slice on even ties.


def take(volume, axis, index):
    return np.take(volume, index, axis=axis).T  # Rows = second remaining axis.


def crop_window(mask2d, margin=30):
    """Row/column limits around the reference with a margin (whole slice if empty)."""
    rows, cols = np.nonzero(mask2d)
    if rows.size == 0:
        return (0, mask2d.shape[0]), (0, mask2d.shape[1])
    return ((max(0, rows.min() - margin), min(mask2d.shape[0], rows.max() + margin + 1)),
            (max(0, cols.min() - margin), min(mask2d.shape[1], cols.max() + margin + 1)))


def render_case(case_dir, masks_dir, structures, out_pdf):
    case_dir, masks_dir, out_pdf = pathlib.Path(case_dir), pathlib.Path(masks_dir), pathlib.Path(out_pdf)
    info = json.loads((masks_dir / "masks.json").read_text())
    records = {(m["structure"], m["kind"]): m for m in info["masks"]}
    ct = np.asarray(nib.load(case_dir / "ct.nii.gz").dataobj, np.float32)
    fig, axes = plt.subplots(len(structures), 2, figsize=(7.2, 3.4 * len(structures)), squeeze=False)
    fig.patch.set_facecolor("#1a1a19")
    manifest = {"case": info["case"], "field": info["field"], "criterion": info["criterion"], "M": info["M"],
                "structures": {}}
    for row, structure in enumerate(structures):
        reference = np.asarray(nib.load(case_dir / "segmentations" / f"{structure}.nii.gz").dataobj) > 0
        polarity = records.get((structure, "ceiling"), {}).get("polarity", 1)
        level, width = WINDOWS[1 if polarity >= 0 else -1]
        axial, coronal = best_slice(reference, 2), best_slice(reference, 1)
        dice = {}
        for column, (axis, index, name) in enumerate(((2, axial, "axial"), (1, coronal, "coronal"))):
            ax = axes[row][column]
            ax.imshow(take(ct, axis, index), cmap="gray", vmin=level - width / 2, vmax=level + width / 2,
                      origin="lower", interpolation="nearest")
            for kind, (colour, style) in OVERLAYS.items():
                path = masks_dir / f"{structure}-{kind}.nii.gz"
                if not path.exists():
                    continue
                mask = np.asarray(nib.load(path).dataobj) > 0
                if take(mask, axis, index).any():
                    ax.contour(take(mask, axis, index), levels=[0.5], colors=[colour], linewidths=1.0,
                               linestyles=style, origin="lower")
                dice[kind] = records.get((structure, kind), {}).get("dice")
            # The reference goes on top so the topology contours never hide it.
            ax.contour(take(reference, axis, index), levels=[0.5], colors=[REFERENCE], linewidths=1.8, origin="lower")
            (r0, r1), (c0, c1) = crop_window(take(reference, axis, index))
            ax.set_ylim(r0, r1), ax.set_xlim(c0, c1)
            ax.set_xticks([]), ax.set_yticks([])
            ax.set_title(f"{structure} · {name} {index}", fontsize=8, color="#f0efec", loc="left")
        text = "  ".join(f"{k} {v:.2f}" for k, v in dice.items() if v is not None)
        axes[row][0].text(0.01, 0.01, f"Dice: {text}", transform=axes[row][0].transAxes, fontsize=7,
                          color="#c3c2b7", va="bottom")
        manifest["structures"][structure] = {"slice": axial, "coronal": coronal, "dice": dice}
    handles = [plt.Line2D([], [], color=REFERENCE, label="reference")] + [
        plt.Line2D([], [], color=c, linestyle=s, label=k) for k, (c, s) in OVERLAYS.items()]
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=7, frameon=False, labelcolor="#f0efec")
    fig.suptitle(f"{info['case']} · {info['field']} · {info['criterion']} · M = {info['M']}", fontsize=9,
                 color="#f0efec", x=0.01, ha="left")
    out_pdf.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_pdf, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)
    out_pdf.with_suffix(".json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cases", type=pathlib.Path, default=HERE / "qualitative-cases.json")
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--dataset", type=pathlib.Path, default=ROOT / "dataset/Totalsegmentator_dataset_small_v201")
    parser.add_argument("--derived", type=pathlib.Path, default=ROOT / "dataset/derived")
    parser.add_argument("--results", type=pathlib.Path, default=ROOT / "results")
    parser.add_argument("--tool", type=pathlib.Path, default=ROOT / "build/topology_eval")
    args = parser.parse_args(argv)
    spec = json.loads(args.cases.read_text())
    commit = run_eval.git_commit()
    for item in spec["cases"]:
        case_dir = args.dataset / item["case"]
        field = run_eval.parse_field(item["field"])
        derived = args.derived / item["case"]
        sigma = run_eval.noise_estimate(case_dir / "ct.nii.gz", derived)["sigma_hat"]
        path = run_eval.ensure_field(case_dir / "ct.nii.gz", derived, field)
        out = args.results / args.run_id / item["name"]
        command = [str(args.tool), "--case", str(case_dir), "--structures", ",".join(item["structures"]),
                   "--case-id", item["case"], "--field-name", field["name"], "--commit", commit,
                   "--sigma-hat", repr(float(sigma)), "--out", str(out), "--levels", str(item.get("M", 64)),
                   "--export-masks", ",".join(item["structures"]),
                   "--export-criterion", item.get("criterion", "volume"), "--export-level", str(item.get("M", 64))]
        if path:
            command += ["--analysis-field", str(path)]
        subprocess.run(command, check=True)
        render_case(case_dir, out / "masks", item["structures"], out / f"{item['name']}.pdf")
        print(f"{item['name']}: {out / (item['name'] + '.pdf')}  ({item['why']})")


if __name__ == "__main__":
    main()
