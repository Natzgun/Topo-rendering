#!/usr/bin/env python3
"""Generate the analysis fields and the noise estimate of each patient, without running any tree.

    prime-run python tools/research/make_fields.py --cases tools/research/cases-test.txt --fields gauss1,tgv1

Finished fields are kept (the manifest holds the hash of the CT). tgv fields need the GPU; the
cloud run (docs/ejecucion-en-la-nube.md) never generates them, it reads these.
"""
import argparse
import pathlib
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import run_eval  # noqa: E402


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cases", required=True, help="a file with one patient per line, or ids separated by commas")
    parser.add_argument("--fields", default="gauss1,tgv1")
    parser.add_argument("--dataset", type=pathlib.Path, default=ROOT / "dataset/Totalsegmentator_dataset_small_v201")
    parser.add_argument("--derived", type=pathlib.Path, default=ROOT / "dataset/derived")
    args = parser.parse_args(argv)
    source = pathlib.Path(args.cases)
    cases = ([line.strip() for line in source.read_text().splitlines() if line.strip()] if source.is_file()
             else [part for part in args.cases.split(",") if part])
    fields = [run_eval.parse_field(name) for name in args.fields.split(",") if name]
    for case in cases:
        ct, derived = args.dataset / case / "ct.nii.gz", args.derived / case
        run_eval.noise_estimate(ct, derived)
        for field in fields:
            if run_eval.cached_field(ct, derived, field) is not None or field["method"] == "raw":
                print(f"{case} {field['name']}: already done", flush=True)
                continue
            started = time.perf_counter()
            run_eval.ensure_field(ct, derived, field)
            print(f"{case} {field['name']}: {time.perf_counter() - started:.0f} s", flush=True)


if __name__ == "__main__":
    main()
