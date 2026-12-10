#!/usr/bin/env python3
"""Run viewer_eval on an explicit list of patients (docs/plan-pruebas.md).

    run_viewer_eval.py --cases s0965 --run-id viewer-pilot-1 [--resume]

One process per (patient, field, tree, configuration), one at a time, so build time and peak
memory belong to it. Each process runs on at most 14 CPUs and is paused while the CPU package is at
85 C or more (thermal.py); the paused seconds are written to timings.csv. Results go to results/<run-id>/ and are never overwritten: an existing
run-id needs --resume, which keeps finished combinations and retries the failed ones.
"""
import argparse
import json
import os
import pathlib
import shutil
import sys
import time

import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import run_eval  # noqa: E402
import thermal  # noqa: E402

TREES = ("split", "merge", "contour", "trilinear", "baselines")
CONFIGS = ("viewer", "controlled")
CRITERIA = ("hypervolume", "volume", "persistence")
TABLES = ("trees", "structures", "pairs", "navigation", "baselines")


def split_list(text):
    return [part for part in text.split(",") if part]


def combinations(cases, fields, trees, configs):
    for case in cases:
        for field in fields:
            for tree in trees:
                # The comparators do not depend on a tree configuration.
                for config in (configs if tree != "baselines" else configs[:1]):
                    yield case, field, tree, config


def folder(run_dir, case, field, tree, config):
    return run_dir / "cases" / case / field / (tree if tree == "baselines" else f"{tree}-{config}")


def run_one(run_dir, case, field, tree, config, args, structures, commit):
    out = folder(run_dir, case, field["name"], tree, config)
    label = f"{case} {field['name']} {tree} {config}"
    if (out / "run.json").exists():
        return f"{label}: done earlier"
    if out.exists():
        shutil.rmtree(out)  # Only an unfinished or failed attempt of this run.
    ct = args.dataset / case / "ct.nii.gz"
    derived = args.derived / case
    sigma = run_eval.noise_estimate(ct, derived)["sigma_hat"]
    path = run_eval.ensure_field(ct, derived, field)
    command = [str(args.tool), "--case", str(args.dataset / case), "--box", args.box,
               "--criteria", ",".join(args.criteria), "--case-id", case, "--field-name", field["name"], "--tree", tree, "--config", config,
               "--box-samples", str(args.box_samples), "--sigma-hat", repr(float(sigma)), "--commit", commit,
               "--out", str(out)]
    if args.listed_structures:
        command += ["--structures", ",".join(structures)]
    if args.tree_cache:
        command += ["--tree-cache", str(args.tree_cache)]
    if path:
        command += ["--analysis-field", str(path)]
    if args.memory_max and shutil.which("systemd-run"):
        # A process that outgrows the limit is stopped instead of freezing the desktop.
        command = ["systemd-run", "--user", "--scope", "-q", "-p", f"MemoryMax={args.memory_max}",
                   "-p", "MemorySwapMax=0", *command]
    started = time.perf_counter()
    cpus = thermal.cool_cpus(args.cpus) if args.cpus else None  # 0: share the machine, no pinning
    log = run_dir / "logs" / f"{case}-{field['name']}-{tree}-{config}.log"
    prefix = f"[{case} {field['name']} {tree} {config}]"
    print(f"{prefix} start", flush=True)
    result = thermal.run(command, sensor=args.temp_file, pause_c=args.max_temp, resume_c=args.resume_temp,
                         preexec=lambda: (cpus and os.sched_setaffinity(0, cpus), os.nice(5)), log=log,
                         echo=lambda line: print(f"{prefix} {line}", flush=True))
    seconds = time.perf_counter() - started
    out.mkdir(parents=True, exist_ok=True)
    # Pausing changes no result, but it lengthens build times; keep both facts with the output.
    (out / "thermal.json").write_text(json.dumps({"paused_s": round(result.paused_seconds, 1), "cpus": len(cpus or [])}))
    if result.returncode or not (out / "run.json").exists():
        reason = (result.stdout.strip().splitlines() or [""])[-1][:300]
        (out / "error.txt").write_text(f"exit {result.returncode}\n{reason}\n")
        return f"{label}: FAILED after {seconds:.0f} s (exit {result.returncode}) {reason}"
    return f"{label}: {seconds:.0f} s"


def platform_profile():
    """The firmware power profile: build times are only comparable within one."""
    path = pathlib.Path("/sys/firmware/acpi/platform_profile")
    return path.read_text().strip() if path.exists() else "unknown"


def assemble(run_dir, groups):
    for table in TABLES:
        parts = sorted(run_dir.glob(f"cases/*/*/*/{table}.csv"))
        frames = [pd.read_csv(p) for p in parts]
        frames = [f for f in frames if len(f)]
        if not frames:
            continue
        frame = pd.concat(frames, ignore_index=True)
        if "structure" in frame:
            frame.insert(2, "group", frame["structure"].map(groups).fillna("other"))
        frame.to_csv(run_dir / f"{table}.csv", index=False)
    timings, failures = [], []
    for path in sorted(run_dir.glob("cases/*/*/*/")):
        case, field, name = path.relative_to(run_dir).parts[1:4]
        tree, _, config = name.partition("-")
        row = {"case": case, "field": field, "tree": tree, "config": config or "viewer"}
        if (path / "run.json").exists():
            data = json.loads((path / "run.json").read_text())
            heat = path / "thermal.json"
            heat = json.loads(heat.read_text()) if heat.exists() else {}
            timings.append({**row, "seconds": data.get("total_s"), "peak_mb": data.get("peak_mb"),
                            "paused_s": heat.get("paused_s"), "cpus": heat.get("cpus")})
        elif (path / "error.txt").exists():
            failures.append({**row, "error": " ".join((path / "error.txt").read_text().split())})
    if timings:
        pd.DataFrame(timings).to_csv(run_dir / "timings.csv", index=False)
    pd.DataFrame(failures, columns=["case", "field", "tree", "config", "error"]).to_csv(
        run_dir / "failures.csv", index=False)
    return failures


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cases", type=split_list, required=True, help="patients, comma separated (never implicit)")
    parser.add_argument("--fields", type=split_list, default=["raw", "gauss1", "tgv1"])
    parser.add_argument("--trees", type=split_list, default=list(TREES))
    parser.add_argument("--configs", type=split_list, default=list(CONFIGS))
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--dataset", type=pathlib.Path, default=ROOT / "dataset/Totalsegmentator_dataset_small_v201")
    parser.add_argument("--derived", type=pathlib.Path, default=ROOT / "dataset/derived")
    parser.add_argument("--results", type=pathlib.Path, default=ROOT / "results")
    parser.add_argument("--tool", type=pathlib.Path, default=ROOT / "build/viewer_eval")
    parser.add_argument("--tree-cache", type=pathlib.Path, default=None,
                        help="directory of persisted trees (default: none, every tree is built)")
    parser.add_argument("--box", choices=("ct", "structures"), default="structures",
                        help="structures: one box that holds every evaluated structure (default); "
                             "ct: body boxes cut from the CT")
    parser.add_argument("--listed-structures", action="store_true",
                        help="evaluate only the structures of structures.json (default: every mask of the case)")
    parser.add_argument("--criteria", type=split_list, default=["hypervolume", "volume"],
                        help="branch criteria to build and score; hypervolume is required (default: "
                             "hypervolume,volume; persistence was studied on the first five patients)")
    parser.add_argument("--structures", type=pathlib.Path, default=HERE / "structures.json")
    parser.add_argument("--box-samples", type=int, default=13_500_000)
    parser.add_argument("--memory-max", default="22G", help="memory limit per process through systemd; empty: none")
    parser.add_argument("--cpus", type=int, default=14, help="logical CPUs, one per physical core first; 0: do not pin")
    parser.add_argument("--max-temp", type=float, default=thermal.PAUSE_C, help="pause from this CPU temperature (C)")
    parser.add_argument("--resume-temp", type=float, default=thermal.RESUME_C)
    parser.add_argument("--temp-file", type=pathlib.Path, default=thermal.package_sensor(),
                        help="temperature input in millidegrees (default: CPU package sensor)")
    args = parser.parse_args(argv)
    unknown = [t for t in args.trees if t not in TREES] + [c for c in args.configs if c not in CONFIGS]
    if unknown or not args.cases:
        parser.error(f"unknown tree or configuration: {unknown}" if unknown else "no patients given")
    if "hypervolume" not in args.criteria or set(args.criteria) - set(CRITERIA):
        parser.error(f"--criteria must be a list of {CRITERIA} that includes hypervolume")

    run_dir = args.results / args.run_id
    if run_dir.exists() and not args.resume:
        parser.error(f"{run_dir} exists; choose a new --run-id or pass --resume")
    fields = [run_eval.parse_field(spec) for spec in args.fields]
    groups = run_eval.groups_of(args.structures)
    commit = run_eval.git_commit()
    run_dir.mkdir(parents=True, exist_ok=True)
    with (run_dir / "runs.jsonl").open("a") as log:
        log.write(json.dumps({"commit": commit, "cases": args.cases, "fields": args.fields, "trees": args.trees,
                              "configs": args.configs, "box_samples": args.box_samples,
                              "box": args.box, "all_structures": not args.listed_structures,
                              "criteria": ",".join(args.criteria), "tree_cache": bool(args.tree_cache),
                              "platform_profile": platform_profile(), "structures": groups, "started": time.strftime("%Y-%m-%dT%H:%M:%S")}) + "\n")
    for case, field, tree, config in combinations(args.cases, fields, args.trees, args.configs):
        print(run_one(run_dir, case, field, tree, config, args, list(groups), commit), flush=True)
        assemble(run_dir, groups)
    failures = assemble(run_dir, groups)
    print(f"assembled {run_dir}; failures: {len(failures)}")


if __name__ == "__main__":
    main()
