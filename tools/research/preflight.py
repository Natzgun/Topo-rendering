#!/usr/bin/env python3
"""Check that every patient of a cloud run has all its data before any computation starts.

    preflight.py --cases tools/research/cases-test.txt --fields gauss1

The cloud machine has no GPU and must not generate anything: a missing or stale analysis field
would be regenerated there (a field such as tgv1 needs torch and CUDA), and a different field changes the results.
Every non-raw field therefore has to exist already, with the manifest hash of the CT beside it.
Exit status 1 lists what is missing.
"""
import argparse
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import denoise  # noqa: E402
import run_eval  # noqa: E402


def check(cases, dataset, derived, fields, min_masks=117):
    problems = []
    for case in cases:
        ct = dataset / case / "ct.nii.gz"
        if not ct.exists():
            problems.append(f"{case}: missing {ct.name}")
            continue
        masks = list((dataset / case / "segmentations").glob("*.nii.gz"))
        if len(masks) < min_masks:
            problems.append(f"{case}: only {len(masks)} masks, {min_masks} expected")
        for name in fields:
            field = run_eval.parse_field(name)
            if field["method"] == "raw":
                continue
            path = derived / case / f"field-{name}.nii.gz"
            manifest = denoise.manifest_path(path)
            if not path.exists() or not manifest.exists():
                problems.append(f"{case}: missing field {name} ({path.name} and its manifest)")
            elif run_eval.cached_field(ct, derived / case, field) is None:
                problems.append(f"{case}: stale field {name}: its manifest hash does not match the CT")
    return problems


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cases", required=True, help="a file with one patient per line, or ids separated by commas")
    parser.add_argument("--fields", default="gauss1")
    parser.add_argument("--dataset", type=pathlib.Path, default=ROOT / "dataset/Totalsegmentator_dataset_small_v201")
    parser.add_argument("--derived", type=pathlib.Path, default=ROOT / "dataset/derived")
    parser.add_argument("--min-masks", type=int, default=117)
    args = parser.parse_args(argv)
    source = pathlib.Path(args.cases)
    cases = ([line.strip() for line in source.read_text().splitlines() if line.strip()] if source.is_file()
             else [part for part in args.cases.split(",") if part])
    problems = check(cases, args.dataset, args.derived, [f for f in args.fields.split(",") if f], args.min_masks)
    if problems:
        print("\n".join(problems))
        print(f"{len(problems)} problems in {len(cases)} patients")
        raise SystemExit(1)
    print(f"ready: {len(cases)} patients with CT, {args.min_masks} masks and fields {args.fields}")


if __name__ == "__main__":
    main()
