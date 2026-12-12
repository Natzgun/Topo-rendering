#!/usr/bin/env python3
"""Run several patients at once, one run_viewer_eval.py per worker, and merge them into one run.

    run_parallel.py --workers 6 --cases-file tools/research/cases-test.txt --run-id prueba-v1 \
        [any run_viewer_eval.py option: --fields, --trees, --memory-max, --tool, ...]

More cores do not speed up one patient (the trilinear tree uses at most 8 threads and the TTK trees
one), so the throughput comes from patients in parallel. Workers share the machine and are not pinned
to CPUs. Each process keeps its own memory limit (--memory-max): size the machine for
workers x the largest process (about 14 GB with the PL contour tree on a 18 M voxel box).
Workers write to <run-id>-w1, <run-id>-w2, ...; when all end their folders are merged into <run-id>.
"""
import argparse
import json
import pathlib
import shutil
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import run_eval  # noqa: E402
import run_viewer_eval  # noqa: E402


def deal(cases, workers):
    """Round robin, so each worker gets a similar mix; never more workers than patients."""
    hands = [cases[i::workers] for i in range(workers)]
    return [hand for hand in hands if hand]


def merge(results, run_id, worker_ids, groups):
    target = results / run_id
    target.mkdir(parents=True)
    lines = []
    for worker in worker_ids:
        folder = results / worker
        if not folder.exists():
            continue
        for part in ("cases", "logs"):
            if (folder / part).exists():
                shutil.copytree(folder / part, target / part, dirs_exist_ok=True)
        if (folder / "runs.jsonl").exists():
            lines += (folder / "runs.jsonl").read_text().splitlines()
        shutil.rmtree(folder)
    (target / "runs.jsonl").write_text("\n".join(lines) + "\n")
    return run_viewer_eval.assemble(target, groups)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
                                     allow_abbrev=False)
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--cases", type=run_viewer_eval.split_list, default=None)
    parser.add_argument("--cases-file", type=pathlib.Path, default=None)
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--results", type=pathlib.Path, default=ROOT / "results")
    parser.add_argument("--resume", action="store_true", help="continue worker folders left by an interrupted run")
    parser.add_argument("--structures", type=pathlib.Path, default=HERE / "structures.json")
    args, passthrough = parser.parse_known_args(argv)
    if bool(args.cases) == bool(args.cases_file) or args.workers < 1:
        parser.error("give exactly one of --cases or --cases-file, and --workers >= 1")
    cases = args.cases or [line.strip() for line in args.cases_file.read_text().splitlines() if line.strip()]
    if (args.results / args.run_id).exists():
        parser.error(f"{args.results / args.run_id} exists: workers are merged only once; choose a new --run-id")
    hands = deal(cases, args.workers)
    ids = [f"{args.run_id}-w{i + 1}" for i in range(len(hands))]
    if not args.resume and any((args.results / worker).exists() for worker in ids):
        parser.error("worker folders exist from an interrupted run; pass --resume or choose a new --run-id")
    print(f"{len(cases)} patients, {len(hands)} workers: " +
          "; ".join(f"{worker}: {','.join(hand)}" for worker, hand in zip(ids, hands)), flush=True)
    processes = [subprocess.Popen([sys.executable, str(HERE / "run_viewer_eval.py"), "--cases", ",".join(hand),
                                   "--run-id", worker, "--results", str(args.results), "--cpus", "0",
                                   *(["--resume"] if args.resume else []), *passthrough])
                 for worker, hand in zip(ids, hands)]
    codes = [process.wait() for process in processes]
    failures = merge(args.results, args.run_id, ids, run_eval.groups_of(args.structures))
    import viewer_report  # Imported late: it pulls matplotlib, which the workers do not need.
    summary = viewer_report.terminal_summary(args.results / args.run_id)
    (args.results / args.run_id / "resumen.txt").write_text(summary)
    print(summary, flush=True)
    print(f"merged {args.results / args.run_id}; combination failures: {len(failures)}; "
          f"workers that crashed: {sum(code != 0 for code in codes)}")
    if any(codes):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
