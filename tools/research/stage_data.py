#!/usr/bin/env python3
"""Collect exactly the files a cloud run reads, in the layout the runner expects.

    stage_data.py --cases tools/research/cases-test.txt --fields gauss1,tgv1 --out /data/stage

Per patient: ct.nii.gz, the segmentation masks, the analysis fields with their manifests and
noise.json. Files are hard-linked when the staging folder is on the same disk (no copy, no extra
space) and copied otherwise. Upload the result as it is; the fields must come from this machine,
because the cloud machine has no GPU and a regenerated field would change the results.
"""
import argparse
import os
import pathlib
import shutil
import sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def place(source, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists():
        target.unlink()
    try:
        os.link(source, target)
    except OSError:
        shutil.copy2(source, target)


def stage(cases, dataset, derived, fields, out):
    count = 0
    for case in cases:
        wanted = [(dataset / case / "ct.nii.gz", out / "dataset" / case / "ct.nii.gz")]
        wanted += [(m, out / "dataset" / case / "segmentations" / m.name)
                   for m in sorted((dataset / case / "segmentations").glob("*.nii.gz"))]
        for name in fields:
            if name == "raw":
                continue
            for suffix in (".nii.gz", ".json"):
                wanted.append((derived / case / f"field-{name}{suffix}", out / "derived" / case / f"field-{name}{suffix}"))
        wanted.append((derived / case / "noise.json", out / "derived" / case / "noise.json"))
        for source, target in wanted:
            if not source.exists():
                raise FileNotFoundError(f"{case}: {source} does not exist; nothing is staged for an incomplete patient")
        for source, target in wanted:
            place(source, target)
            count += 1
    return count


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cases", required=True, help="a file with one patient per line, or ids separated by commas")
    parser.add_argument("--fields", default="gauss1,tgv1")
    parser.add_argument("--out", type=pathlib.Path, required=True)
    parser.add_argument("--dataset", type=pathlib.Path, default=ROOT / "dataset/Totalsegmentator_dataset_small_v201")
    parser.add_argument("--derived", type=pathlib.Path, default=ROOT / "dataset/derived")
    args = parser.parse_args(argv)
    source = pathlib.Path(args.cases)
    cases = ([line.strip() for line in source.read_text().splitlines() if line.strip()] if source.is_file()
             else [part for part in args.cases.split(",") if part])
    count = stage(cases, args.dataset, args.derived, [f for f in args.fields.split(",") if f], args.out)
    print(f"staged {count} files for {len(cases)} patients in {args.out}")


if __name__ == "__main__":
    main()
