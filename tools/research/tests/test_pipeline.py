"""WP4: case split, field specs, run assembly and statistics (no datasets needed)."""
import json
import pathlib
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import figures  # noqa: E402
import make_split  # noqa: E402
import run_eval  # noqa: E402
import select_params  # noqa: E402


def meta(n=30):
    types = ["ct thorax-abdomen-pelvis", "ct polytrauma", "ct pelvis", "ct thorax-neck", "ct whole body",
             "ct neck-thorax-abdomen-pelvis", "ct angiography thorax-abdomen-pelvis", "ct hip right"]
    return [{"image_id": f"s{i:04d}", "study_type": types[i % len(types)], "split": "train"} for i in range(n)]


def test_split_is_deterministic_disjoint_and_follows_the_rule():
    rows = meta()
    coverage = {r["image_id"]: (0.5 if r["image_id"] == "s0001" else 1.0) for r in rows}
    first = make_split.select_cases(rows, coverage, dev=4, test=6, seed=7)
    again = make_split.select_cases(rows, coverage, dev=4, test=6, seed=7)
    assert first == again
    assert len(first["dev"]) == 4 and len(first["test"]) == 6
    assert not set(first["dev"]) & set(first["test"])
    chosen = set(first["dev"]) | set(first["test"])
    eligible = {r["image_id"] for r in rows if make_split.covers_thorax_and_abdomen(r["study_type"])}
    assert chosen <= eligible - {"s0001"}, "cases below the coverage threshold or the field of view are excluded"
    assert "s0002" not in eligible and "s0003" not in eligible  # pelvis, thorax-neck


@pytest.mark.parametrize("spec,expected", [
    ("raw", {"method": "raw"}),
    ("gauss1", {"method": "gauss", "--sigma-mm": "1"}),
    ("gauss0.5", {"method": "gauss", "--sigma-mm": "0.5"}),
    ("bm4d1.5", {"method": "bm4d", "--bm4d-factor": "1.5"}),
    ("tgv0.5", {"method": "tgv", "--tgv-weight": "0.5"}),
    ("median3", {"method": "median", "--median-size": "3"}),
])
def test_field_specs(spec, expected):
    parsed = run_eval.parse_field(spec)
    assert parsed["method"] == expected["method"]
    for key, value in expected.items():
        if key != "method":
            assert parsed["args"][parsed["args"].index(key) + 1] == value


@pytest.mark.parametrize("spec", ["wavelet2", "median", "median2", "median3.5", "median1"])
def test_unknown_field_spec_is_rejected(spec):
    with pytest.raises(ValueError):
        run_eval.parse_field(spec)


def test_assemble_concatenates_cases_and_adds_groups(tmp_path):
    groups = {"liver": "compact", "aorta": "vessel"}
    for case in ("s1", "s2"):
        out = tmp_path / "cases" / case / "raw"
        out.mkdir(parents=True)
        pd.DataFrame({"case": [case, case], "field": ["raw", "raw"], "structure": ["liver", "aorta"],
                      "ceiling": [0.5, 0.25]}).to_csv(out / "structures.csv", index=False)
        pd.DataFrame({"case": [case], "field": ["raw"], "a": ["liver"], "b": ["aorta"]}).to_csv(out / "pairs.csv", index=False)
        for name in ("discovery", "fields"):
            pd.DataFrame({"case": [case], "field": ["raw"]}).to_csv(out / f"{name}.csv", index=False)
        (out / "run.json").write_text(json.dumps({"seconds": {"total": 1.5}, "peak_rss_mb": 10}))
    run_eval.assemble(tmp_path, groups)
    structures = pd.read_csv(tmp_path / "structures.csv")
    assert len(structures) == 4 and set(structures["group"]) == {"compact", "vessel"}
    pairs = pd.read_csv(tmp_path / "pairs.csv")
    assert list(pairs["group_a"]) == ["compact", "compact"] and list(pairs["group_b"]) == ["vessel", "vessel"]
    assert (tmp_path / "discovery.csv").exists() and (tmp_path / "fields.csv").exists()


def test_parameter_selection_uses_median_ceiling_and_prefers_milder_on_ties():
    rows = []
    for case in ("a", "b", "c"):
        for field, value in (("raw", 0.2), ("gauss0.5", 0.6), ("gauss1", 0.6), ("gauss2", 0.4),
                             ("tgv0.5", 0.3), ("tgv1", 0.8), ("bm4d1", 0.5), ("bm4d1.5", 0.7)):
            rows.append({"case": case, "field": field, "M": 64, "criterion": "volume", "structure": "liver",
                         "ceiling": value, "status": "ok"})
    chosen = select_params.choose(pd.DataFrame(rows))
    assert chosen == {"gauss": "gauss0.5", "tgv": "tgv1", "bm4d": "bm4d1.5"}


def test_bootstrap_is_deterministic_and_brackets_the_mean():
    differences = np.array([0.1, 0.2, 0.15, 0.05, 0.3, 0.12])
    low, high = figures.bootstrap_ci(differences, repeats=2000, seed=1)
    assert (low, high) == figures.bootstrap_ci(differences, repeats=2000, seed=1)
    assert low < differences.mean() < high


def test_auc_matches_mann_whitney():
    scores = np.array([0.1, 0.4, 0.35, 0.8, 0.7])
    labels = np.array([0, 0, 1, 1, 1])
    assert figures.auc(scores, labels) == pytest.approx(5 / 6)
    assert np.isnan(figures.auc(scores, np.zeros(5)))


def test_cached_field_lookup_never_generates(tmp_path):
    ct = tmp_path / "ct.nii.gz"
    ct.write_bytes(b"fake ct bytes")
    field = run_eval.parse_field("bm4d1")
    assert run_eval.cached_field(ct, tmp_path, field) is None, "a missing field is not generated"
    out = tmp_path / "field-bm4d1.nii.gz"
    out.write_bytes(b"field")
    (tmp_path / "field-bm4d1.json").write_text(json.dumps({"sha256_input": "stale"}))
    assert run_eval.cached_field(ct, tmp_path, field) is None, "a stale field is not used"
    (tmp_path / "field-bm4d1.json").write_text(json.dumps({"sha256_input": run_eval.denoise.sha256(ct)}))
    assert run_eval.cached_field(ct, tmp_path, field) == out
    assert run_eval.cached_field(ct, tmp_path, run_eval.parse_field("raw")) is None


def test_parameter_selection_leaves_partially_covered_families_pending():
    rows = []
    for case in ("a", "b", "c"):
        for field, value in (("raw", 0.2), ("gauss1", 0.5)):
            rows.append({"case": case, "field": field, "M": 64, "criterion": "volume", "structure": "liver",
                         "ceiling": value, "status": "ok"})
    rows.append({"case": "a", "field": "bm4d1", "M": 64, "criterion": "volume", "structure": "liver",
                 "ceiling": 0.9, "status": "ok"})
    chosen, pending = select_params.choose_with_coverage(pd.DataFrame(rows))
    assert chosen == {"gauss": "gauss1"}
    assert pending == {"bm4d": {"bm4d1": 1}}


def test_markdown_table_without_tabulate():
    table = pd.DataFrame({"compact": [0.5, 0.25], "lung": [0.75, np.nan]},
                         index=pd.Index(["raw", "gauss2"], name="field"))
    text = figures.markdown_table(table)
    assert text.splitlines()[0] == "| field | compact | lung |"
    assert text.splitlines()[1] == "|---|---|---|"
    assert "| gauss2 | 0.25 |  |" in text


def test_figure_fields_use_raw_and_frozen_fields_with_full_coverage(tmp_path):
    rows = [{"case": c, "field": f, "status": "ok"} for c in "abc" for f in ("raw", "gauss1", "gauss2")]
    rows.append({"case": "a", "field": "bm4d1", "status": "ok"})
    frozen = tmp_path / "params-frozen.json"
    frozen.write_text(json.dumps({"chosen": {"gauss": "gauss2"}}))
    shown, excluded = figures.figure_fields(pd.DataFrame(rows), frozen)
    assert shown == ["raw", "gauss2"]
    assert excluded == {"bm4d1": 1}
    shown, excluded = figures.figure_fields(pd.DataFrame(rows), tmp_path / "missing.json")
    assert shown == ["raw", "gauss1", "gauss2"] and excluded == {"bm4d1": 1}
