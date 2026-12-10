"""Stage exactly the files a cloud run reads, in the layout the runner expects."""
import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import stage_data  # noqa: E402


def populate(root, case):
    folder = root / "dataset" / case
    (folder / "segmentations").mkdir(parents=True)
    (folder / "ct.nii.gz").write_bytes(b"ct")
    (folder / "meta.json").write_bytes(b"extra")
    for name in ("liver", "aorta"):
        (folder / "segmentations" / f"{name}.nii.gz").write_bytes(name.encode())
    derived = root / "derived" / case
    derived.mkdir(parents=True)
    for name in ("gauss1", "tgv1", "gauss2", "tgv0.5"):
        (derived / f"field-{name}.nii.gz").write_bytes(name.encode())
        (derived / f"field-{name}.json").write_text("{}")
    (derived / "noise.json").write_text("{}")


def test_only_what_a_run_reads_is_staged(tmp_path):
    populate(tmp_path, "s0001")
    populate(tmp_path, "s0002")
    out = tmp_path / "stage"
    staged = stage_data.stage(["s0001"], tmp_path / "dataset", tmp_path / "derived", ["gauss1", "tgv1"], out)
    files = sorted(str(p.relative_to(out)) for p in out.rglob("*") if p.is_file())
    assert files == sorted([
        "dataset/s0001/ct.nii.gz", "dataset/s0001/segmentations/aorta.nii.gz",
        "dataset/s0001/segmentations/liver.nii.gz",
        "derived/s0001/field-gauss1.nii.gz", "derived/s0001/field-gauss1.json",
        "derived/s0001/field-tgv1.nii.gz", "derived/s0001/field-tgv1.json", "derived/s0001/noise.json"])
    assert staged == len(files)
    assert (out / "dataset/s0001/ct.nii.gz").read_bytes() == b"ct", "content is identical, never regenerated"


def test_staging_twice_is_harmless_and_missing_data_stops_it(tmp_path):
    populate(tmp_path, "s0001")
    args = (["s0001"], tmp_path / "dataset", tmp_path / "derived", ["tgv1"], tmp_path / "stage")
    stage_data.stage(*args)
    stage_data.stage(*args)
    with pytest.raises(FileNotFoundError):
        stage_data.stage(["s0009"], tmp_path / "dataset", tmp_path / "derived", ["tgv1"], tmp_path / "stage")
