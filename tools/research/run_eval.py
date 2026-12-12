#!/usr/bin/env python3
"""Run topology_eval over a case list and fields, then assemble results/<run-id>/.

    run_eval.py --cases tools/research/cases-dev.txt --fields raw,gauss0.5,gauss1,gauss2,bm4d1,bm4d1.5 \
                --run-id dev-v1 [--jobs 3 --threads 6]

Fields are generated on demand into dataset/derived/<id>/field-<spec>.nii.gz (reused when the
manifest's input hash matches). The noise estimate sigma_hat of the raw CT normalizes z for
every field, so z is in units of the acquisition noise. Finished case/field pairs are skipped,
so an interrupted run resumes.
"""
import argparse
import concurrent.futures
import json
import pathlib
import re
import subprocess
import sys
import time

import nibabel as nib
import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import denoise  # noqa: E402

TABLES = ("structures", "pairs", "discovery", "fields")


def parse_field(spec):
    if spec == "raw":
        return {"name": spec, "method": "raw", "args": []}
    match = re.fullmatch(r"(gauss|tgv|bm4d)(\d+(?:\.\d+)?)|(median)([3579]|\d*[13579])", spec)
    if not match or (match.group(3) and int(match.group(4)) < 3):
        raise ValueError(f"unknown field spec {spec!r} (expected raw, gauss<sigma_mm>, median<odd voxels, 3 or more>, "
                         "tgv<weight> or bm4d<factor>)")
    method, value = (match.group(1), match.group(2)) if match.group(1) else (match.group(3), match.group(4))
    flag = {"gauss": "--sigma-mm", "median": "--median-size", "tgv": "--tgv-weight", "bm4d": "--bm4d-factor"}[method]
    return {"name": spec, "method": method, "args": [flag, value]}


def groups_of(path=HERE / "structures.json"):
    groups = json.loads(pathlib.Path(path).read_text())["groups"]
    return {name: group for group, names in groups.items() for name in names}


def git_commit():
    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True,
                                check=True).stdout.strip()
        dirty = subprocess.run(["git", "status", "--porcelain", "--untracked-files=no"], cwd=ROOT,
                               capture_output=True, text=True).stdout.strip()
        return commit + ("-dirty" if dirty else "")
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def noise_estimate(ct, derived):
    """sigma_hat of the raw CT, cached next to the derived fields."""
    path = derived / "noise.json"
    sha = denoise.sha256(ct)
    if path.exists():
        cached = json.loads(path.read_text())
        if cached.get("sha256_input") == sha:
            return cached
    volume = np.asarray(nib.load(ct).dataobj, dtype=np.float32)
    estimate = denoise.estimate_noise(volume)
    estimate["sha256_input"] = sha
    derived.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(estimate, indent=2) + "\n")
    return estimate


def cached_field(ct, derived, field):
    """Path of an up-to-date cached field, or None (raw, missing or stale). Never generates."""
    if field["method"] == "raw":
        return None
    out = derived / f"field-{field['name']}.nii.gz"
    manifest = denoise.manifest_path(out)
    if out.exists() and manifest.exists():
        if json.loads(manifest.read_text()).get("sha256_input") == denoise.sha256(ct):
            return out
    return None


def ensure_field(ct, derived, field):
    """Path of the analysis field (None for raw), generated when missing or stale."""
    if field["method"] == "raw":
        return None
    cached = cached_field(ct, derived, field)
    if cached:
        return cached
    out = derived / f"field-{field['name']}.nii.gz"
    subprocess.run([sys.executable, str(HERE / "denoise.py"), "--ct", str(ct), "--method", field["method"],
                    *field["args"], "--out", str(out)], check=True)
    return out


def run_case(case, field, args, structures, commit):
    out = args.results / args.run_id / "cases" / case / field["name"]
    if (out / "run.json").exists():
        return f"{case}/{field['name']}: done earlier"
    case_dir = args.dataset / case
    ct = case_dir / "ct.nii.gz"
    derived = args.derived / case
    sigma = noise_estimate(ct, derived)["sigma_hat"]
    if field["method"] in args.existing_only:
        path = cached_field(ct, derived, field)
        if path is None:
            return f"{case}/{field['name']}: skipped (no cached field; --existing-only {field['method']})"
    else:
        path = ensure_field(ct, derived, field)
    command = [str(args.tool), "--case", str(case_dir), "--structures", ",".join(structures),
               "--case-id", case, "--field-name", field["name"], "--commit", commit,
               "--threads", str(args.threads), "--out", str(out)]
    if sigma:
        command += ["--sigma-hat", repr(float(sigma))]
    if path:
        command += ["--analysis-field", str(path)]
    started = time.perf_counter()
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode:
        out.mkdir(parents=True, exist_ok=True)
        (out / "error.txt").write_text(result.stdout + result.stderr)
        return f"{case}/{field['name']}: FAILED ({result.stderr.strip()[:200]})"
    return f"{case}/{field['name']}: {time.perf_counter() - started:.0f} s"


def assemble(run_dir, groups):
    run_dir = pathlib.Path(run_dir)
    for table in TABLES:
        parts = sorted(run_dir.glob(f"cases/*/*/{table}.csv"))
        if not parts:
            continue
        frame = pd.concat([pd.read_csv(p) for p in parts], ignore_index=True)
        if table == "structures":
            frame.insert(3, "group", frame["structure"].map(groups))
        if table == "pairs":
            frame.insert(4, "group_a", frame["a"].map(groups))
            frame.insert(5, "group_b", frame["b"].map(groups))
        frame.to_csv(run_dir / f"{table}.csv", index=False)
    timings = []
    for path in sorted(run_dir.glob("cases/*/*/run.json")):
        data = json.loads(path.read_text())
        timings.append({"case": path.parent.parent.name, "field": path.parent.name,
                        "seconds": data.get("seconds", {}).get("total"), "peak_rss_mb": data.get("peak_rss_mb")})
    if timings:
        pd.DataFrame(timings).to_csv(run_dir / "timings.csv", index=False)
    failures = sorted(str(p.parent.relative_to(run_dir)) for p in run_dir.glob("cases/*/*/error.txt"))
    return failures


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cases", type=pathlib.Path, required=True)
    parser.add_argument("--fields", default="raw,gauss1")
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--dataset", type=pathlib.Path, default=ROOT / "dataset/Totalsegmentator_dataset_small_v201")
    parser.add_argument("--derived", type=pathlib.Path, default=ROOT / "dataset/derived")
    parser.add_argument("--results", type=pathlib.Path, default=ROOT / "results")
    parser.add_argument("--tool", type=pathlib.Path, default=ROOT / "build/topology_eval")
    parser.add_argument("--structures", type=pathlib.Path, default=HERE / "structures.json")
    parser.add_argument("--existing-only", default="", type=lambda text: set(filter(None, text.split(","))),
                        help="methods evaluated only where the field is already cached (e.g. bm4d)")
    parser.add_argument("--jobs", type=int, default=2, help="parallel topology_eval processes (~4 GB each)")
    parser.add_argument("--threads", type=int, default=6, help="oracle threads per process")
    args = parser.parse_args(argv)

    cases = [line.strip() for line in args.cases.read_text().splitlines() if line.strip()]
    fields = [parse_field(spec) for spec in args.fields.split(",")]
    groups = groups_of(args.structures)
    commit = git_commit()
    run_dir = args.results / args.run_id
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "run.json").write_text(json.dumps({
        "run_id": args.run_id, "commit": commit, "cases_file": str(args.cases), "cases": cases,
        "fields": [f["name"] for f in fields], "structures": groups, "tool": str(args.tool),
        "started": time.strftime("%Y-%m-%dT%H:%M:%S")}, indent=2) + "\n")
    # Fields of one case are generated sequentially (BM4D is memory hungry); cases run in parallel.
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        jobs = [pool.submit(lambda c=c: [run_case(c, f, args, list(groups), commit) for f in fields]) for c in cases]
        for job in concurrent.futures.as_completed(jobs):
            for line in job.result():
                print(line, flush=True)
    failures = assemble(run_dir, groups)
    print(f"assembled {run_dir}; failures: {failures or 'none'}")


if __name__ == "__main__":
    main()
