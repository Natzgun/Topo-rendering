"""Generate the analysis fields and the noise estimate of each patient, without running any tree."""
import pathlib
import sys

import nibabel as nib
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import make_fields  # noqa: E402
import preflight  # noqa: E402


def dataset(tmp_path, cases=("s0001", "s0002")):
    for case in cases:
        folder = tmp_path / "dataset" / case
        (folder / "segmentations").mkdir(parents=True)
        volume = np.random.default_rng(3).normal(0, 20, (10, 10, 10)).astype(np.int16)
        nib.save(nib.Nifti1Image(volume, np.diag([1.5, 1.5, 1.5, 1])), folder / "ct.nii.gz")
        nib.save(nib.Nifti1Image(np.zeros((10, 10, 10), np.uint8), np.eye(4)), folder / "segmentations" / "a.nii.gz")
    return ["--dataset", str(tmp_path / "dataset"), "--derived", str(tmp_path / "derived")]


def test_fields_and_noise_are_created_and_pass_the_preflight(tmp_path):
    common = dataset(tmp_path)
    make_fields.main(["--cases", "s0001,s0002", "--fields", "raw,gauss1", *common])
    for case in ("s0001", "s0002"):
        assert (tmp_path / "derived" / case / "field-gauss1.nii.gz").exists()
        assert (tmp_path / "derived" / case / "noise.json").exists()
    assert preflight.check(["s0001", "s0002"], tmp_path / "dataset", tmp_path / "derived", ["raw", "gauss1"],
                           min_masks=1) == []


def test_finished_fields_are_not_regenerated(tmp_path):
    common = dataset(tmp_path, ("s0001",))
    make_fields.main(["--cases", "s0001", "--fields", "gauss1", *common])
    field = tmp_path / "derived" / "s0001" / "field-gauss1.nii.gz"
    before = field.stat().st_mtime_ns
    make_fields.main(["--cases", "s0001", "--fields", "gauss1", *common])
    assert field.stat().st_mtime_ns == before
