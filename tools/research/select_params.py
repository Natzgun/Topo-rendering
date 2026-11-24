#!/usr/bin/env python3
"""Freeze the analysis-field parameters using development cases only.

Criterion (fixed a priori): highest median, across patients, of the patient's mean Dice
ceiling at M = 64 over evaluable structures and the three criteria. Ties go to the milder
parameter (smaller Gaussian sigma or BM4D factor), which preserves thin barriers.

    select_params.py --run results/dev-v1 --out tools/research/params-frozen.json
"""
import argparse
import json
import pathlib
import re

import pandas as pd


def choose(structures, level=64):
    rows = structures[(structures["status"] == "ok") & (structures["M"] == level)]
    per_patient = rows.groupby(["field", "case"])["ceiling"].mean()
    score = per_patient.groupby("field").median()
    chosen = {}
    for family in ("gauss", "tgv", "bm4d"):
        candidates = [(f, float(re.sub(r"^[a-z]+(?:4d)?", "", f))) for f in score.index if f.startswith(family)]
        if candidates:
            # Highest score first; on ties the smaller (milder) parameter wins.
            chosen[family] = sorted(candidates, key=lambda c: (-round(score[c[0]], 12), c[1]))[0][0]
    return chosen


def choose_with_coverage(structures, level=64):
    """choose() restricted to families evaluated on every development patient.

    A family with fewer patients (e.g. BM4D computed only for some cases) stays pending,
    with its per-field patient counts, instead of being compared on a different set.
    """
    ok = structures[(structures["status"] == "ok") & (structures["M"] == level)]
    patients = ok["case"].nunique()
    coverage = ok.groupby("field")["case"].nunique()
    complete = coverage[coverage == patients].index
    pending = {}
    for family in ("gauss", "tgv", "bm4d"):
        partial = {f: int(n) for f, n in coverage.items() if f.startswith(family) and n < patients}
        if partial:
            pending[family] = partial
    chosen = choose(structures[structures["field"].isin(complete)], level)
    return {k: v for k, v in chosen.items() if k not in pending}, pending


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run", type=pathlib.Path, required=True)
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path(__file__).resolve().parent / "params-frozen.json")
    args = parser.parse_args(argv)
    structures = pd.read_csv(args.run / "structures.csv")
    chosen, pending = choose_with_coverage(structures)
    cases = sorted(structures["case"].unique())
    args.out.write_text(json.dumps({"chosen": chosen, "fields": ["raw", *chosen.values()], "pending": pending,
                                    "criterion": "median over patients of mean ceiling at M=64; ties: milder",
                                    "development_run": str(args.run), "development_cases": cases}, indent=2) + "\n")
    print(json.dumps({"chosen": chosen, "pending": pending}))


if __name__ == "__main__":
    main()
