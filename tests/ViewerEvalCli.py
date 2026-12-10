"""viewer_eval on a synthetic TotalSegmentator-style case (docs/plan-pruebas.md)."""
import csv
import gzip
import pathlib
import struct
import subprocess
import sys
import tempfile

TOOL = sys.argv[1]
DIMS = (14, 17, 10)


def write_nifti(path, values, dtype="int16"):
    header = bytearray(352)
    struct.pack_into("<i", header, 0, 348)
    struct.pack_into("<8h", header, 40, 3, *DIMS, 1, 1, 1, 1)
    code, bits, fmt = {"int16": (4, 16, "h"), "uint8": (2, 8, "B")}[dtype]
    struct.pack_into("<2h", header, 70, code, bits)
    struct.pack_into("<3f", header, 80, 1.5, 1.5, 1.5)
    struct.pack_into("<2f", header, 108, 352.0, 1.0)
    struct.pack_into("<h", header, 254, 2)
    for row in range(3):
        srow = [0.0, 0.0, 0.0, 0.0]
        srow[row] = 1.5
        struct.pack_into("<4f", header, 280 + 16 * row, *srow)
    header[344:348] = b"n+1\0"
    with gzip.open(path, "wb") as output:
        output.write(header)
        output.write(struct.pack(f"<{len(values)}{fmt}", *values))


def voxels():
    for z in range(DIMS[2]):
        for y in range(DIMS[1]):
            for x in range(DIMS[0]):
                yield x, y, z


def inside(p, y0, y1):
    x, y, z = p
    return 3 <= x < 10 and y0 <= y < y1 and 2 <= z < 8


def ct_value(p):
    x, y, z = p
    jitter = (x * 7 + y * 5 + z * 3) % 4
    if not (1 <= x < 13 and 1 <= y < 16):
        return -1000
    if y == 15:
        return 3000 + jitter  # Bright bone plate: it takes the trunk, as bone does in a CT.
    if inside(p, 3, 7) or inside(p, 10, 14):
        return 120 + x  # A ramp: one maximum, hence one branch, per structure.
    if inside(p, 7, 10):
        return 40 + x  # Intensity barrier between the two equal structures.
    return jitter


def run(*args, ok=True):
    result = subprocess.run([TOOL, *args], capture_output=True, text=True, timeout=300)
    if ok and result.returncode:
        raise AssertionError(f"{args} failed:\n{result.stdout}\n{result.stderr}")
    return result


def rows(path):
    with open(path) as handle:
        return list(csv.DictReader(handle))


def expect(condition, what):
    if not condition:
        raise AssertionError(what)


with tempfile.TemporaryDirectory(prefix="viewer-eval-") as directory:
    root = pathlib.Path(directory)
    case = root / "s9999"
    (case / "segmentations").mkdir(parents=True)
    points = list(voxels())
    write_nifti(case / "ct.nii.gz", [ct_value(p) for p in points])
    write_nifti(case / "segmentations" / "kidney_left.nii.gz", [int(inside(p, 3, 7)) for p in points], "uint8")
    write_nifti(case / "segmentations" / "kidney_right.nii.gz", [int(inside(p, 10, 14)) for p in points], "uint8")
    common = ["--case", str(case), "--structures", "kidney_left,kidney_right,liver", "--sigma-hat", "5"]

    listing = run(*common, "--list-boxes").stdout
    expect("box 0: 1 1 0 13 16 10" in listing, f"CT-only body box:\n{listing}")

    # One box that holds every reference structure (the masks define it, not the CT).
    hull = root / "hull"
    run(*common, "--box", "structures", "--tree", "split", "--out", str(hull))
    box = rows(hull / "trees.csv")
    expect(len(box) == 1, f"one box for all structures: {box}")
    corners = [int(box[0][k]) for k in ("x0", "y0", "z0", "x1", "y1", "z1")]
    expect(corners == [3, 3, 2, 10, 14, 8], f"tight box of both kidneys: {corners}")
    held = [r for r in rows(hull / "structures.csv") if r["status"] == "ok"]
    expect(held and all(float(r["inside"]) == 1.0 for r in held), "both kidneys fully inside the hull box")
    expect(run(*common, "--box", "everything", "--tree", "split", "--out", str(root / "bad-box"),
               ok=False).returncode != 0, "unknown --box mode")
    # Without --structures every mask of the case is evaluated.
    everything = root / "all-structures"
    run("--case", str(case), "--sigma-hat", "5", "--box", "structures", "--tree", "split", "--out", str(everything))
    names = {r["structure"] for r in rows(everything / "structures.csv")}
    expect(names == {"kidney_left", "kidney_right"}, f"all masks of the case: {names}")
    expect('"box_mode": "structures"' in (hull / "run.json").read_text(), "run.json records the box mode")

    # The test set skips persistence: only the listed criteria are built and scored.
    for tree in ("trilinear", "split"):
        restricted = root / f"{tree}-two-criteria"
        run(*common, "--criteria", "hypervolume,volume", "--tree", tree, "--out", str(restricted))
        for table in ("structures.csv", "pairs.csv", "navigation.csv"):
            found = {r["criterion"] for r in rows(restricted / table) if r.get("criterion")}
            expect(found <= {"hypervolume", "volume"} and (table == "navigation.csv" and tree == "split" or found),
                   f"{tree} {table}: {found}")
        expect('"criteria": "hypervolume,volume"' in (restricted / "run.json").read_text(), "run.json records criteria")
    expect(run(*common, "--criteria", "volume", "--tree", "split", "--out", str(root / "bad-crit"),
               ok=False).returncode != 0, "the viewer default (hypervolume) must be listed")
    expect(run(*common, "--criteria", "hypervolume,area", "--tree", "split", "--out", str(root / "bad-crit2"),
               ok=False).returncode != 0, "unknown criterion")

    for tree in ("trilinear", "contour", "merge", "split"):
        out = root / tree
        run(*common, "--tree", tree, "--out", str(out))
        trees = rows(out / "trees.csv")
        expect(len(trees) == 1 and trees[0]["verified"] == "1" and int(trees[0]["nodes"]) > 1, f"{tree}: {trees}")
        expect(float(trees[0]["build_s"]) >= 0 and float(trees[0]["peak_mb"]) > 0, f"{tree} cost: {trees}")
        structures = rows(out / "structures.csv")
        missing = [r for r in structures if r["structure"] == "liver"]
        expect(len(missing) == 1 and missing[0]["status"].startswith("not evaluable"), f"{tree}: {missing}")
        ok = [r for r in structures if r["status"] == "ok"]
        expect({r["criterion"] for r in ok} == {"hypervolume", "volume", "persistence"}, f"{tree} criteria")
        expect({r["level"] for r in ok} == {"16", "64", "256", "all"}, f"{tree} levels")
        for r in ok:
            expect(float(r["ceiling_dice"]) + 1e-9 >= float(r["union3_dice"]) >= float(r["block_dice"]) - 1e-9,
                   f"{tree}: ceiling >= union of 3 >= best block: {r}")
            expect(float(r["inside"]) == 1.0, f"{tree}: structure inside the box: {r}")
        expect(all(r["expand_dice"] and r["global_dice"] for r in ok if r["level"] == "64"), f"{tree} expansion")
        pairs = [r for r in rows(out / "pairs.csv") if r["status"] == "ok"]
        expect(pairs and {r["k"] for r in pairs} == {"1", "3"}, f"{tree} pairs: {pairs}")
        expect(all(r["a"] == "kidney_left" and r["b"] == "kidney_right" for r in pairs), f"{tree} candidate pair")
        if tree in ("trilinear", "split"):
            best = [r for r in pairs if r["level"] == "all" and r["k"] == "3" and r["criterion"] == "hypervolume"]
            expect(best[0]["separated"] == "1", f"{tree}: the barrier separates the pair: {best}")
        if tree in ("merge", "split"):
            expect(all(r["barrier_s"] for r in pairs), f"{tree}: barrier index reported")
        if tree == "split":
            expect(float(pairs[0]["barrier_s"]) > 0 and float(pairs[0]["barrier_z"]) > 0, f"barrier: {pairs[0]}")
        if tree == "contour":
            expect(all(r["barrier_s"] == "" for r in pairs), "no barrier index for contour trees")
        navigation = out / "navigation.csv"
        expect(bool(rows(navigation)) == (tree == "trilinear"), f"{tree}: suggestions exist only in trilinear")
        masks = sorted(p.name for p in (out / "masks").glob("*.nii.gz"))
        expect("kidney_left.nii.gz" in masks and "kidney_left__kidney_right-a.nii.gz" in masks, f"{tree}: {masks}")

    # Every tree is persisted: a second run reads it and scores exactly the same.
    cache = root / "tree-cache"
    for tree in ("trilinear", "contour", "merge", "split"):
        first, second = root / f"{tree}-built", root / f"{tree}-cached"
        for out in (first, second):
            run(*common, "--tree", tree, "--tree-cache", str(cache), "--out", str(out))
        expect(rows(first / "trees.csv")[0]["tree_cache"] == "built", f"{tree}: {rows(first / 'trees.csv')}")
        expect(rows(second / "trees.csv")[0]["tree_cache"] == "hit", f"{tree}: {rows(second / 'trees.csv')}")
        for table in ("structures.csv", "pairs.csv", "navigation.csv"):
            expect(rows(first / table) == rows(second / table) == rows(root / tree / table),
                   f"{tree}: cached tree changes {table}")
        expect(rows(root / tree / "trees.csv")[0]["tree_cache"] == "off", f"{tree}: no cache by default")
    expect(len(list(cache.iterdir())) == 4, f"one entry per tree: {list(cache.iterdir())}")

    run(*common, "--tree", "split", "--config", "controlled", "--out", str(root / "controlled"))
    controlled = rows(root / "controlled" / "structures.csv")
    expect({r["criterion"] for r in controlled if r["status"] == "ok"} == {"persistence"}, "controlled config")

    run(*common, "--tree", "baselines", "--out", str(root / "baselines"))
    baselines = [r for r in rows(root / "baselines" / "baselines.csv") if r["status"] == "ok"]
    expect(len(baselines) == 2, f"baselines: {baselines}")
    for r in baselines:
        expect(float(r["connected_dice"]) == 1.0 and 0.6 < float(r["interval_dice"]) < 0.7,
               f"connected threshold separates, a global interval cannot: {r}")

    expect(run(*common, "--tree", "octree", "--out", str(root / "bad"), ok=False).returncode != 0, "unknown tree")
    expect(run(*common, "--out", str(root / "bad"), ok=False).returncode != 0, "--tree is required")
print("PASS viewer_eval CLI: boxes, four trees, pairs, barrier, suggestions, comparators")
