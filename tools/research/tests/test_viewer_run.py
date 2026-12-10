"""Runner of the viewer-tree tests (docs/plan-pruebas.md): explicit patients, no overwrite."""
import pathlib
import stat
import sys
import textwrap
import threading

import nibabel as nib
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import run_viewer_eval  # noqa: E402

FAKE_TOOL = textwrap.dedent("""\
    #!{python}
    import pathlib, sys
    args = dict(zip(sys.argv[1::2], sys.argv[2::2]))
    out = pathlib.Path(args["--out"])
    out.mkdir(parents=True)
    (out / "argv.txt").write_text(" ".join(sys.argv[1:]))
    case, field, tree = args["--case-id"], args["--field-name"], args["--tree"]
    if tree == "merge":
        sys.exit("boom")
    if tree == "baselines":
        (out / "baselines.csv").write_text(f"case,field,structure\\n{{case}},{{field}},liver\\n")
    else:
        (out / "structures.csv").write_text(
            f"case,field,tree,config,structure\\n{{case}},{{field}},{{tree}},{{args['--config']}},liver\\n")
        (out / "pairs.csv").write_text(f"case,field,tree,a,b\\n{{case}},{{field}},{{tree}},liver,aorta\\n")
        (out / "navigation.csv").write_text("case,field,tree\\n")
    (out / "run.json").write_text('{{"total_s": 1, "peak_mb": 2}}')
    """)


@pytest.fixture
def workspace(tmp_path):
    case = tmp_path / "dataset" / "s0001"
    case.mkdir(parents=True)
    random = np.random.default_rng(1)
    nib.save(nib.Nifti1Image(random.normal(0, 10, (24, 24, 24)).astype(np.int16), np.eye(4)), case / "ct.nii.gz")
    tool = tmp_path / "viewer_eval"
    tool.write_text(FAKE_TOOL.format(python=sys.executable))
    tool.chmod(tool.stat().st_mode | stat.S_IXUSR)
    cool = tmp_path / "cool-sensor"  # Tests never depend on the real CPU temperature.
    cool.write_text("40000\n")
    return ["--dataset", str(tmp_path / "dataset"), "--derived", str(tmp_path / "derived"),
            "--results", str(tmp_path / "results"), "--tool", str(tool), "--memory-max", "",
            "--temp-file", str(cool)]


def test_patients_are_always_explicit(workspace):
    with pytest.raises(SystemExit):
        run_viewer_eval.main(["--run-id", "r", *workspace])


def test_runs_every_combination_and_assembles(workspace, tmp_path):
    run_viewer_eval.main(["--cases", "s0001", "--fields", "raw,gauss1", "--run-id", "r", *workspace])
    run = tmp_path / "results" / "r"
    structures = pd.read_csv(run / "structures.csv")
    # Two fields, trilinear, contour and split (merge fails here), two configurations.
    assert len(structures) == 2 * 3 * 2
    assert set(structures["config"]) == {"viewer", "controlled"}
    assert set(structures["group"]) == {"compact"}
    assert len(pd.read_csv(run / "baselines.csv")) == 2
    assert len(pd.read_csv(run / "timings.csv")) == 2 * (3 * 2 + 1)
    failures = pd.read_csv(run / "failures.csv")
    assert len(failures) == 4 and set(failures["tree"]) == {"merge"}
    assert (tmp_path / "derived" / "s0001" / "field-gauss1.nii.gz").exists()


def test_results_are_never_overwritten(workspace, tmp_path):
    args = ["--cases", "s0001", "--fields", "raw", "--trees", "split", "--run-id", "r", *workspace]
    run_viewer_eval.main(args)
    marker = tmp_path / "results" / "r" / "cases" / "s0001" / "raw" / "split-viewer" / "structures.csv"
    marker.write_text(marker.read_text() + "s0001,raw,split,viewer,aorta\n")
    with pytest.raises(SystemExit):
        run_viewer_eval.main(args)
    run_viewer_eval.main([*args, "--resume"])
    assert "aorta" in marker.read_text(), "finished combinations are kept when resuming"


def test_runs_are_guarded_and_record_thermal_pauses(workspace, tmp_path):
    sensor = tmp_path / "temp"
    sensor.write_text("95000\n")
    threading.Timer(1.5, lambda: sensor.write_text("50000\n")).start()
    run_viewer_eval.main(["--cases", "s0001", "--fields", "raw", "--trees", "split", "--configs", "viewer",
                          "--run-id", "r", *workspace, "--temp-file", str(sensor)])  # The later option wins.
    timings = pd.read_csv(tmp_path / "results" / "r" / "timings.csv")
    assert timings["paused_s"].iloc[0] > 0.3 and timings["cpus"].iloc[0] <= 14
    assert "platform_profile" in (tmp_path / "results" / "r" / "runs.jsonl").read_text()


def test_trees_are_cached_across_runs(workspace, tmp_path):
    args = ["--cases", "s0001", "--fields", "raw", "--trees", "split", "--configs", "viewer", *workspace]
    cache = tmp_path / "trees"
    run_viewer_eval.main([*args, "--run-id", "r", "--tree-cache", str(cache)])
    argv = tmp_path / "results" / "r" / "cases" / "s0001" / "raw" / "split-viewer" / "argv.txt"
    assert f"--tree-cache {cache}" in argv.read_text()


def argv_of(tmp_path, run="r"):
    path = tmp_path / "results" / run / "cases" / "s0001" / "raw" / "split-viewer" / "argv.txt"
    return path.read_text().split()


def test_defaults_are_the_test_set_protocol(workspace, tmp_path):
    """One box with every structure of the case, no tree cache, and no persistence."""
    run_viewer_eval.main(["--cases", "s0001", "--fields", "raw", "--trees", "split", "--configs", "viewer",
                          "--run-id", "r", *workspace])
    argv = argv_of(tmp_path)
    assert argv[argv.index("--box") + 1] == "structures"
    assert "--structures" not in argv, "without a list every mask of the case is evaluated"
    assert "--tree-cache" not in argv
    assert argv[argv.index("--criteria") + 1] == "hypervolume,volume"
    runs = (tmp_path / "results" / "r" / "runs.jsonl").read_text()
    assert '"box": "structures"' in runs and '"all_structures": true' in runs
    assert '"criteria": "hypervolume,volume"' in runs and '"tree_cache": false' in runs


def test_the_earlier_protocol_stays_available(workspace, tmp_path):
    run_viewer_eval.main(["--cases", "s0001", "--fields", "raw", "--trees", "split", "--configs", "viewer",
                          "--run-id", "r", "--box", "ct", "--listed-structures", "--criteria",
                          "hypervolume,volume,persistence", "--tree-cache", str(tmp_path / "trees"), *workspace])
    argv = argv_of(tmp_path)
    assert argv[argv.index("--box") + 1] == "ct" and "--structures" in argv
    assert argv[argv.index("--criteria") + 1] == "hypervolume,volume,persistence"
    assert argv[argv.index("--tree-cache") + 1] == str(tmp_path / "trees")


def test_criteria_are_validated(workspace):
    for bad in ("persistence", "hypervolume,area"):
        with pytest.raises(SystemExit):
            run_viewer_eval.main(["--cases", "s0001", "--run-id", "r", "--criteria", bad, *workspace])


def test_progress_is_visible_while_running_and_kept_in_the_log(workspace, tmp_path, capsys):
    run_viewer_eval.main(["--cases", "s0001", "--fields", "raw", "--trees", "split", "--configs", "viewer",
                          "--run-id", "r", *workspace])
    log = tmp_path / "results" / "r" / "logs" / "s0001-raw-split-viewer.log"
    assert log.exists()
    assert "[s0001 raw split viewer] start" in capsys.readouterr().out


def test_zero_cpus_means_no_pinning(workspace, tmp_path):
    run_viewer_eval.main(["--cases", "s0001", "--fields", "raw", "--trees", "split", "--configs", "viewer",
                          "--run-id", "r", "--cpus", "0", *workspace])
    assert pd.read_csv(tmp_path / "results" / "r" / "timings.csv")["cpus"].iloc[0] == 0
