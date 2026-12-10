"""Report of one viewer-tree run: tables and slice overlays."""
import pathlib
import sys

import nibabel as nib
import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import viewer_report  # noqa: E402


def rows(tree, field, structure, level, dice, config="viewer", criterion="hypervolume", inside=1.0):
    return {"case": "s1", "field": field, "group": "compact", "tree": tree, "config": config, "box": 0,
            "structure": structure, "inside": inside, "voxels": 100, "criterion": criterion,
            "viewer_default": 1, "level": level, "trunk_fraction": 0.1, "block_dice": dice,
            "block_coverage": dice, "block_purity": dice, "subtree_dice": dice + .1, "union3_dice": dice + .2,
            "ceiling_dice": dice + .3, "ceiling_k": 7, "expand_dice": dice + .05 if level == "64" else None,
            "global_dice": dice if level == "64" else None, "status": "ok"}


def test_report_tables_and_overlay(tmp_path):
    run = tmp_path / "run"
    run.mkdir()
    structures = [rows(t, f, s, level, d) for t, d in (("split", .5), ("trilinear", .3))
                  for f in ("raw", "tgv1") for s in ("liver", "spleen") for level in ("16", "64", "256", "all")]
    structures.append({**rows("split", "raw", "aorta", "64", .9), "status": "outside every box", "inside": .4})
    pd.DataFrame(structures).to_csv(run / "structures.csv", index=False)
    pd.DataFrame([{"case": "s1", "field": "raw", "tree": "split", "config": "viewer", "a": "liver", "b": "spleen",
                   "criterion": "hypervolume", "viewer_default": 1, "level": "64", "k": k, "dice_a": .8,
                   "dice_b": .75, "leak_ab": 0, "leak_ba": 0, "separated": 1, "exact": 1, "barrier_s": 12,
                   "barrier_z": 1.5, "status": "ok"} for k in (1, 3)]).to_csv(run / "pairs.csv", index=False)
    pd.DataFrame([{"case": "s1", "field": "raw", "tree": "split", "config": "viewer", "box": 0, "voxels": 1000,
                   "nodes": 50, "pre_pruning_hu": 20, "build_s": 1.5, "peak_mb": 100,
                   "verified": 1}]).to_csv(run / "trees.csv", index=False)
    pd.DataFrame([{"case": "s1", "field": "raw", "structure": "liver", "group": "compact", "interval_dice": .4,
                   "connected_dice": .6, "status": "ok"}]).to_csv(run / "baselines.csv", index=False)

    pd.DataFrame([{"case": "s1", "field": "raw", "tree": "split", "config": "viewer", "seconds": 5, "peak_mb": 100,
                   "paused_s": 42.0, "cpus": 12}]).to_csv(run / "timings.csv", index=False)

    data = tmp_path / "dataset" / "s1"
    (data / "segmentations").mkdir(parents=True)
    ct = np.zeros((20, 20, 8), np.int16)
    mask = np.zeros(ct.shape, np.uint8)
    mask[5:12, 5:12, 2:6] = 1
    nib.save(nib.Nifti1Image(ct, np.eye(4)), data / "ct.nii.gz")
    nib.save(nib.Nifti1Image(mask, np.eye(4)), data / "segmentations" / "liver.nii.gz")
    selected = run / "cases" / "s1" / "raw" / "split-viewer" / "masks"
    selected.mkdir(parents=True)
    nib.save(nib.Nifti1Image(mask, np.eye(4)), selected / "liver.nii.gz")

    viewer_report.main(["--run", str(run), "--dataset", str(tmp_path / "dataset"), "--overlays", "liver,spleen"])
    text = (run / "report" / "report.md").read_text()
    for needle in ("Verificación", "Estructura por árbol", "liver", "0.50", "0.30", "Separabilidad", "Costo",
                   "Fuera de la tabla principal", "aorta"):
        assert needle in text, needle
    assert "pausa térmica (s)" in text and "42.00" in text, "paused builds must be visible in the cost table"
    assert (run / "report" / "overlays" / "s1-raw-liver.png").stat().st_size > 1000
