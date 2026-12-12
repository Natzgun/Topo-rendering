"""Several patients at once: one runner per worker, results merged into a single run."""
import pathlib
import stat
import sys

import nibabel as nib
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import run_parallel  # noqa: E402
import run_viewer_eval  # noqa: E402
from test_viewer_run import FAKE_TOOL  # noqa: E402


@pytest.fixture
def workspace(tmp_path):
    for case in ("s0001", "s0002", "s0003"):
        folder = tmp_path / "dataset" / case
        folder.mkdir(parents=True)
        nib.save(nib.Nifti1Image(np.random.default_rng(1).normal(0, 10, (24, 24, 24)).astype(np.int16), np.eye(4)),
                 folder / "ct.nii.gz")
    tool = tmp_path / "viewer_eval"
    tool.write_text(FAKE_TOOL.format(python=sys.executable))
    tool.chmod(tool.stat().st_mode | stat.S_IXUSR)
    cool = tmp_path / "cool-sensor"  # Tests never depend on the real CPU temperature.
    cool.write_text("40000\n")
    return ["--dataset", str(tmp_path / "dataset"), "--derived", str(tmp_path / "derived"),
            "--results", str(tmp_path / "results"), "--tool", str(tool), "--memory-max", "",
            "--temp-file", str(cool)]


COMMON = ["--fields", "raw", "--trees", "split,baselines", "--configs", "viewer"]


def test_cases_are_dealt_round_robin_and_workers_never_idle():
    assert run_parallel.deal(["a", "b", "c", "d", "e"], 2) == [["a", "c", "e"], ["b", "d"]]
    assert run_parallel.deal(["a", "b"], 5) == [["a"], ["b"]]


def test_workers_run_together_and_merge_into_one_run(workspace, tmp_path, capfd):
    run_parallel.main(["--workers", "2", "--cases", "s0001,s0002,s0003", "--run-id", "p", *COMMON, *workspace])
    results = tmp_path / "results"
    assert (results / "p").is_dir() and not list(results.glob("p-w*")), "worker folders are merged away"
    structures = pd.read_csv(results / "p" / "structures.csv")
    assert set(structures["case"]) == {"s0001", "s0002", "s0003"}
    assert len(pd.read_csv(results / "p" / "timings.csv")) == 3 * 2
    assert (results / "p" / "logs" / "s0002-raw-split-viewer.log").exists()
    assert len((results / "p" / "runs.jsonl").read_text().splitlines()) == 2, "one record per worker"
    argv = (results / "p" / "cases" / "s0001" / "raw" / "split-viewer" / "argv.txt").read_text().split()
    assert "--tree-cache" not in argv and argv[argv.index("--criteria") + 1] == "hypervolume,volume"
    timings = pd.read_csv(results / "p" / "timings.csv")
    assert set(timings["cpus"]) == {0}, "workers share the machine: no CPU pinning"
    shown = capfd.readouterr().out
    assert "[s0001 raw split viewer]" in shown, "every line of the live log names its patient, field and tree"
    assert "Resumen de p" in shown and (results / "p" / "resumen.txt").read_text().startswith("Resumen de p")


def test_a_merged_run_is_never_overwritten(workspace):
    args = ["--workers", "2", "--cases", "s0001,s0002", "--run-id", "p", *COMMON, *workspace]
    run_parallel.main(args)
    with pytest.raises(SystemExit):
        run_parallel.main(args)


def test_a_crashed_worker_still_merges_what_finished(workspace, tmp_path):
    (tmp_path / "dataset" / "s0002" / "ct.nii.gz").unlink()  # The runner cannot even read this patient.
    with pytest.raises(SystemExit) as stop:
        run_parallel.main(["--workers", "2", "--cases", "s0001,s0002", "--run-id", "p", *COMMON, *workspace])
    assert stop.value.code == 1
    assert set(pd.read_csv(tmp_path / "results" / "p" / "structures.csv")["case"]) == {"s0001"}
