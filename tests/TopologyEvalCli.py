"""WP1/WP3: topology_eval on a synthetic TotalSegmentator-style case."""
import csv
import gzip
import pathlib
import struct
import subprocess
import sys
import tempfile

TOOL = sys.argv[1]
DIMS = (13, 5, 5)


def write_nifti(path, values, spacing=(1.5, 1.5, 1.5), origin=(-10.0, 4.0, 2.0), dtype="int16"):
    header = bytearray(352)
    struct.pack_into("<i", header, 0, 348)
    struct.pack_into("<8h", header, 40, 3, *DIMS, 1, 1, 1, 1)
    code, bits, fmt = {"int16": (4, 16, "h"), "uint8": (2, 8, "B"), "float32": (16, 32, "f")}[dtype]
    struct.pack_into("<2h", header, 70, code, bits)
    struct.pack_into("<3f", header, 80, *spacing)
    struct.pack_into("<2f", header, 108, 352.0, 1.0)
    header[123] = 0  # TotalSegmentator v2 leaves xyzt_units unset.
    struct.pack_into("<h", header, 254, 2)
    for row in range(3):
        srow = [0.0, 0.0, 0.0, origin[row]]
        srow[row] = spacing[row]
        struct.pack_into("<4f", header, 280 + 16 * row, *srow)
    header[344:348] = b"n+1\0"
    with gzip.open(path, "wb") as output:
        output.write(header)
        output.write(struct.pack(f"<{len(values)}{fmt}", *values))


def index(x, y, z):
    return (z * DIMS[1] + y) * DIMS[0] + x


def block(x0, x1):
    return {index(x, y, z) for z in range(1, 4) for y in range(1, 4) for x in range(x0, x1)}


def run(*args, ok=True):
    result = subprocess.run([TOOL, *args], capture_output=True, text=True, timeout=60)
    if ok and result.returncode:
        raise AssertionError(f"{args} failed:\n{result.stdout}\n{result.stderr}")
    return result


with tempfile.TemporaryDirectory(prefix="topology-eval-") as directory:
    root = pathlib.Path(directory)
    case = root / "s9999"
    (case / "segmentations").mkdir(parents=True)
    count = DIMS[0] * DIMS[1] * DIMS[2]
    a, barrier, b = block(1, 4), block(4, 9), block(9, 12)
    ct = [100 if i in a or i in b else 40 if i in barrier else 0 for i in range(count)]
    write_nifti(case / "ct.nii.gz", ct)
    write_nifti(case / "segmentations" / "kidney_left.nii.gz", [int(i in a) for i in range(count)], dtype="uint8")
    write_nifti(case / "segmentations" / "kidney_right.nii.gz", [int(i in b) for i in range(count)], dtype="uint8")
    write_nifti(case / "segmentations" / "pancreas.nii.gz", [0] * count, dtype="uint8")

    listing = run("--list", "--case", str(case)).stdout
    for needle in ("kidney_left", "kidney_right", "not evaluable: empty mask", "units assumed mm"):
        if needle not in listing:
            raise AssertionError(f"--list misses {needle!r}:\n{listing}")
    rows = [line.split() for line in listing.splitlines() if line.startswith("kidney_")]
    if not all(row[1] == "27" and row[-1] == "+1" for row in rows):
        raise AssertionError(f"--list voxels/polarity:\n{listing}")

    common = ["--case", str(case), "--structures", "kidney_left,kidney_right,pancreas,liver",
              "--case-id", "s9999", "--field-name", "raw", "--sigma-hat", "10", "--levels", "1,8,64"]
    run(*common, "--out", str(root / "first"))
    run(*common, "--out", str(root / "second"), "--threads", "3")
    for name in ("structures.csv", "pairs.csv", "discovery.csv", "fields.csv"):
        first, second = (root / "first" / name).read_bytes(), (root / "second" / name).read_bytes()
        if first != second or not first:
            raise AssertionError(f"{name} is not reproducible")
    if '"sigma_hat": 10' not in (root / "first" / "run.json").read_text():
        raise AssertionError("run.json lacks the identity of the run")

    with open(root / "first" / "pairs.csv") as handle:
        pairs = list(csv.DictReader(handle))
    kidneys = [p for p in pairs if {p["a"], p["b"]} == {"kidney_left", "kidney_right"}]
    if not kidneys or any(p["pass"] != "40" or p["s"] != "60" or p["z"] != "6" or p["status"] != "ok" or
                          p["pass_first"] != "40" or p["s_first"] != "60" or p["coherence_a"] != "100"
                          for p in kidneys):
        raise AssertionError(f"Pair separability: {kidneys}")
    if not any(p["status"].startswith("not evaluable") for p in pairs if "pancreas" in (p["a"], p["b"])):
        raise AssertionError("Pairs with a non-evaluable structure must be written with their status")

    with open(root / "first" / "structures.csv") as handle:
        structures = list(csv.DictReader(handle))
    right = [r for r in structures if r["structure"] == "kidney_right" and r["criterion"] == "volume" and r["M"] == "64"]
    if len(right) != 1 or right[0]["ceiling"] != "1" or right[0]["oracle_dice"] != "1":
        raise AssertionError(f"Ceiling/oracle of the dying blob: {right}")
    statuses = {r["structure"]: r["status"] for r in structures}
    if statuses.get("pancreas") != "not evaluable: empty mask" or statuses.get("liver") != "not evaluable: missing mask":
        raise AssertionError(f"Non-evaluable structures must be rows with a status: {statuses}")

    # Masks for qualitative figures (ceiling, best subtree, oracle component).
    run(*common, "--out", str(root / "masks-run"), "--export-masks", "kidney_right,kidney_left",
        "--export-criterion", "volume", "--export-level", "64")
    def voxels(path):
        with gzip.open(path, "rb") as handle:
            data = handle.read()
        return sum(data[352:])
    for kind in ("ceiling", "subtree", "oracle"):
        path = root / "masks-run" / "masks" / f"kidney_right-{kind}.nii.gz"
        if not path.exists() or voxels(path) != 27:
            raise AssertionError(f"{kind} mask of the dying blob must hold its 27 voxels: {path}")
    if not (root / "masks-run" / "masks" / "masks.json").exists():
        raise AssertionError("masks.json must record the identity of the exported masks")

    # The analysis field replaces the CT values; a field on another grid is rejected.
    write_nifti(root / "field.nii.gz", [v / 2 for v in ct], dtype="float32")
    run(*common, "--analysis-field", str(root / "field.nii.gz"), "--out", str(root / "half"))
    with open(root / "half" / "pairs.csv") as handle:
        half = [p for p in csv.DictReader(handle) if p["a"] == "kidney_left" and p["b"] == "kidney_right"]
    if half[0]["pass"] != "20" or half[0]["s"] != "30":
        raise AssertionError(f"The analysis field was not used: {half}")
    write_nifti(root / "moved.nii.gz", ct, origin=(0.0, 0.0, 0.0), dtype="float32")
    moved = run(*common, "--analysis-field", str(root / "moved.nii.gz"), "--out", str(root / "moved"), ok=False)
    if moved.returncode == 0 or "affine" not in moved.stderr:
        raise AssertionError(f"A field on another grid must be rejected: {moved.stderr}")
bench = subprocess.run([TOOL, "--benchmark-voxels", "40000", "--budget-mb", "4096"], capture_output=True, text=True,
                       timeout=60)
if bench.returncode or "benchmark 40000 voxels" not in bench.stdout or "peak" not in bench.stdout:
    raise AssertionError(f"Benchmark: {bench.stdout}\n{bench.stderr}")
tight = subprocess.run([TOOL, "--benchmark-voxels", "40000", "--budget-mb", "1"], capture_output=True, text=True,
                       timeout=60)
if tight.returncode == 0 or "exceeds the budget" not in tight.stderr:
    raise AssertionError(f"An exceeded memory budget must fail: {tight.stderr}")
print("PASS topology_eval: listing, reproducible CSV, separability, statuses and analysis field")
