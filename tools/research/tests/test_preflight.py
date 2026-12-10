"""Pre-flight check of the data a cloud run needs: nothing may be generated or missing there."""
import json
import pathlib
import sys

import nibabel as nib
import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import denoise  # noqa: E402
import preflight  # noqa: E402


def make_case(root, name, masks=3, fields=("gauss1", "tgv1"), stale=()):
    case = root / "dataset" / name
    (case / "segmentations").mkdir(parents=True)
    ct = case / "ct.nii.gz"
    nib.save(nib.Nifti1Image(np.random.default_rng(1).normal(0, 10, (8, 8, 8)).astype(np.int16), np.eye(4)), ct)
    for i in range(masks):
        nib.save(nib.Nifti1Image(np.zeros((8, 8, 8), np.uint8), np.eye(4)), case / "segmentations" / f"m{i}.nii.gz")
    derived = root / "derived" / name
    derived.mkdir(parents=True)
    for field in fields:
        out = derived / f"field-{field}.nii.gz"
        out.write_bytes(b"field")
        sha = "stale" if field in stale else denoise.sha256(ct)
        denoise.manifest_path(out).write_text(json.dumps({"sha256_input": sha}))
    return case


def check(root, cases, **kwargs):
    kwargs.setdefault("fields", ["gauss1", "tgv1"])
    kwargs.setdefault("min_masks", 3)
    return preflight.check(cases, root / "dataset", root / "derived", **kwargs)


def test_a_complete_case_has_no_problems(tmp_path):
    make_case(tmp_path, "s0001")
    assert check(tmp_path, ["s0001"]) == []


def test_every_missing_piece_is_named(tmp_path):
    make_case(tmp_path, "s0001", masks=2)
    make_case(tmp_path, "s0002", fields=("gauss1",))
    make_case(tmp_path, "s0003", stale=("tgv1",))
    problems = check(tmp_path, ["s0001", "s0002", "s0003", "s0004"])
    text = "\n".join(problems)
    assert "s0001" in text and "2 masks" in text
    assert "s0002" in text and "tgv1" in text and "missing" in text
    assert "s0003" in text and "stale" in text
    assert "s0004" in text and "ct.nii.gz" in text


def test_raw_needs_no_field_and_the_cloud_never_generates_one(tmp_path):
    make_case(tmp_path, "s0001", fields=())
    assert check(tmp_path, ["s0001"], fields=["raw"]) == []
    assert any("gauss1" in p for p in check(tmp_path, ["s0001"], fields=["raw", "gauss1"]))


def test_command_line_exit_code(tmp_path, capsys):
    make_case(tmp_path, "s0001")
    base = ["--dataset", str(tmp_path / "dataset"), "--derived", str(tmp_path / "derived"), "--min-masks", "3",
            "--fields", "gauss1,tgv1"]
    preflight.main(["--cases", "s0001", *base])
    assert "ready" in capsys.readouterr().out
    with pytest.raises(SystemExit) as stop:
        preflight.main(["--cases", "s0001,s0002", *base])
    assert stop.value.code == 1
    assert "s0002" in capsys.readouterr().out
