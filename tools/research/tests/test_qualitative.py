"""WP6: qualitative slice figures from exported topology masks."""
import json
import pathlib
import sys

import nibabel as nib
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import qualitative  # noqa: E402


def test_best_slice_maximizes_reference_area():
    mask = np.zeros((6, 5, 7), bool)
    mask[1:3, 1:3, 2] = True
    mask[1:5, 1:4, 4] = True
    assert qualitative.best_slice(mask, axis=2) == 4
    assert qualitative.best_slice(np.zeros((3, 3, 3), bool), axis=2) == 1


def test_crop_window_frames_the_reference():
    mask = np.zeros((100, 80), bool)
    mask[40:50, 10:20] = True
    assert qualitative.crop_window(mask, margin=5) == ((35, 55), (5, 25))
    assert qualitative.crop_window(np.zeros((4, 3), bool)) == ((0, 4), (0, 3))


def write(path, data, dtype):
    image = nib.Nifti1Image(data.astype(dtype), np.diag([1.5, 1.5, 1.5, 1]))
    nib.save(image, path)


def test_render_writes_a_figure_and_manifest(tmp_path):
    shape = (20, 18, 12)
    ct = np.full(shape, -100.0)
    reference = np.zeros(shape, bool)
    reference[5:12, 4:10, 3:9] = True
    ct[reference] = 60
    case = tmp_path / "s0001"
    (case / "segmentations").mkdir(parents=True)
    write(case / "ct.nii.gz", ct, np.int16)
    write(case / "segmentations" / "liver.nii.gz", reference, np.uint8)
    masks = tmp_path / "masks"
    masks.mkdir()
    for kind, region in (("ceiling", reference), ("subtree", reference), ("oracle", np.roll(reference, 2, 0))):
        write(masks / f"liver-{kind}.nii.gz", region, np.uint8)
    (masks / "masks.json").write_text(json.dumps({"case": "s0001", "field": "gauss1", "criterion": "volume", "M": 64,
        "masks": [{"structure": "liver", "kind": k, "dice": 0.5, "polarity": 1} for k in ("ceiling", "subtree", "oracle")]}))
    out = tmp_path / "figure.pdf"
    manifest = qualitative.render_case(case, masks, ["liver"], out)
    assert out.exists() and out.stat().st_size > 1000
    assert manifest["structures"]["liver"]["slice"] == 5
    assert set(manifest["structures"]["liver"]["dice"]) == {"ceiling", "subtree", "oracle"}
    assert json.loads(out.with_suffix(".json").read_text())["case"] == "s0001"
