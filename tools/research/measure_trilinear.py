#!/usr/bin/env python3
"""WP2 measurement: exact trilinear contour tree per analysis field on fixed boxes.

    measure_trilinear.py --out results/wp2/trilinear.csv

Runs build/trilinear_production on the same native box with the raw CT and each cached field,
recording nodes, construction seconds and peak RSS (from /usr/bin/time). Run it on an idle
machine: timings are only comparable within one run.
"""
import argparse
import csv
import pathlib
import re
import subprocess

ROOT = pathlib.Path(__file__).resolve().parents[2]
TS = ROOT / "dataset/Totalsegmentator_dataset_small_v201"
CASES = [
    # (label, ct, derived dir, box low+high, fields)
    ("TotalSegmentator s1372 abdomen 64^3", TS / "s1372/ct.nii.gz", ROOT / "dataset/derived/s1372",
     (90, 90, 180, 154, 154, 244), ("raw", "gauss0.5", "gauss1", "gauss2", "bm4d1", "bm4d1.5")),
    ("TotalSegmentator s1372 abdomen 96^3", TS / "s1372/ct.nii.gz", ROOT / "dataset/derived/s1372",
     (74, 74, 164, 170, 170, 260), ("raw", "gauss1", "bm4d1")),
    ("CT-ORG 8 kidney box 128x96x96", ROOT / "dataset/CT-ORG/volume/volume-8.nii.gz", ROOT / "dataset/derived/ctorg-8",
     (190, 190, 300, 318, 286, 396), ("raw", "gauss1")),
]


def measure(ct, field, box, threads):
    command = ["/usr/bin/time", "-f", "PEAK %M", str(ROOT / "build/trilinear_production"), "--ct-file", str(ct),
               "--box", *map(str, box), "--kernel-threads", str(threads)]
    if field:
        command += ["--analysis-field", str(field)]
    result = subprocess.run(command, capture_output=True, text=True, timeout=7200)
    text = result.stdout + result.stderr
    nodes = re.search(r"nodes (\d+)", text)
    seconds = re.search(r"seconds ([0-9.]+)", text)
    peak = re.search(r"PEAK (\d+)", text)
    return {"nodes": nodes and int(nodes.group(1)), "seconds": seconds and float(seconds.group(1)),
            "peak_mb": peak and round(int(peak.group(1)) / 1024), "status": "ok" if result.returncode == 0 else
            text.strip().splitlines()[-1][:200]}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=pathlib.Path, default=ROOT / "results/wp2/trilinear.csv")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args(argv)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, ["case", "field", "box", "nodes", "seconds", "peak_mb", "status"])
        writer.writeheader()
        for label, ct, derived, box, fields in CASES:
            for name in fields:
                field = None if name == "raw" else derived / f"field-{name}.nii.gz"
                if field is not None and not field.exists():
                    writer.writerow({"case": label, "field": name, "box": box, "status": "no cached field"})
                    continue
                row = {"case": label, "field": name, "box": box, **measure(ct, field, box, args.threads)}
                writer.writerow(row)
                handle.flush()
                print(row, flush=True)


if __name__ == "__main__":
    main()
