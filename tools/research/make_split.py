#!/usr/bin/env python3
"""Development / test split of TotalSegmentator cases, fixed before any result is seen.

Rule (a priori, recorded in split.json):
  1. study_type covers thorax and abdomen ("thorax" and "abdomen", "polytrauma" or "whole body");
  2. at least `min_coverage` of the evaluated structures have a non-empty mask (field of view);
  3. eligible IDs are sorted, shuffled with a fixed seed, and the first `dev` go to development,
     the next `test` to test. Each image ID is treated as one patient (the dataset has no patient key).

    make_split.py --dataset dataset/Totalsegmentator_dataset_small_v201 --out tools/research
"""
import argparse
import csv
import json
import pathlib
import random

import nibabel as nib
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent


def covers_thorax_and_abdomen(study_type):
    text = study_type.lower()
    return ("thorax" in text and "abdomen" in text) or "polytrauma" in text or "whole body" in text


def structure_names(path=HERE / "structures.json"):
    groups = json.loads(pathlib.Path(path).read_text())["groups"]
    return [name for names in groups.values() for name in names]


def mask_coverage(case_dir, names):
    present = 0
    for name in names:
        path = pathlib.Path(case_dir) / "segmentations" / f"{name}.nii.gz"
        if path.exists() and np.asarray(nib.load(path).dataobj).any():
            present += 1
    return present / len(names)


def select_cases(rows, coverage, dev=10, test=40, seed=20261123, min_coverage=0.8):
    eligible = sorted(r["image_id"] for r in rows
                      if covers_thorax_and_abdomen(r["study_type"]) and coverage.get(r["image_id"], 0) >= min_coverage)
    random.Random(seed).shuffle(eligible)
    return {"dev": eligible[:dev], "test": eligible[dev:dev + test]}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dataset", type=pathlib.Path, required=True)
    parser.add_argument("--out", type=pathlib.Path, default=HERE)
    parser.add_argument("--dev", type=int, default=10)
    parser.add_argument("--test", type=int, default=40)
    parser.add_argument("--seed", type=int, default=20261123)
    parser.add_argument("--min-coverage", type=float, default=0.8)
    args = parser.parse_args(argv)
    with open(args.dataset / "meta.csv", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle, delimiter=";"))
    names = structure_names()
    coverage = {r["image_id"]: mask_coverage(args.dataset / r["image_id"], names)
                for r in rows if covers_thorax_and_abdomen(r["study_type"])}
    split = select_cases(rows, coverage, args.dev, args.test, args.seed, args.min_coverage)
    for part in ("dev", "test"):
        (args.out / f"cases-{part}.txt").write_text("\n".join(split[part]) + "\n")
    eligible = sorted(k for k, v in coverage.items() if v >= args.min_coverage)
    (args.out / "split.json").write_text(json.dumps({
        "dataset": str(args.dataset), "seed": args.seed, "min_coverage": args.min_coverage,
        "rule": "study_type covers thorax+abdomen (or polytrauma/whole body); coverage >= min_coverage; "
                "sorted IDs shuffled with seed; first dev to development, next test to test",
        "eligible": len(eligible), "coverage": coverage, **split}, indent=2) + "\n")
    print(f"eligible {len(eligible)}; dev {len(split['dev'])}; test {len(split['test'])}")


if __name__ == "__main__":
    main()
