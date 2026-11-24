"""Exercise rectangular medical domains and persistent medical topology caches."""
import gzip
import pathlib
import struct
import subprocess
import sys
import tempfile


def write_volume(path, labels, compressed=True):
    header = bytearray(352)
    struct.pack_into("<i", header, 0, 348)
    struct.pack_into("<8h", header, 40, 3, 5, 3, 3, 1, 1, 1, 1)
    struct.pack_into("<2h", header, 70, 4, 16)
    struct.pack_into("<2f", header, 108, 352.0, 1.0)
    header[123] = 2
    struct.pack_into("<h", header, 254, 1)
    for offset in (280, 300, 320):
        struct.pack_into("<f", header, offset, 1.0)
    header[344:348] = b"n+1\0"
    values = []
    for z in range(3):
        for y in range(3):
            for x in range(5):
                # The second maximum is intentionally outside the organ label.
                values.append((1 if x == 1 else 2 if x == 3 else 0)
                              * int(y == 1 and z == 1) if labels else
                              100 * int(x in (1, 3) and y == 1 and z == 1))
    with (gzip.open(path, "wb") if compressed else path.open("wb")) as output:
        output.write(header)
        output.write(struct.pack("<45h", *values))


with tempfile.TemporaryDirectory(prefix="trilinear-viewer-") as directory:
    root = pathlib.Path(directory)
    # Accommodate both the repository default and the preserved user loader.
    for suffix in ("0", "8"):
        write_volume(root / f"volume-{suffix}.nii.gz", False)
        write_volume(root / f"labels-{suffix}.nii.gz", True)
    result = subprocess.run(
        [sys.argv[1], "--ct", "--ct-dir", directory, "--medical-mode", "trilinear",
         "--ct-preview", "--frames", "2", "--screenshot", str(root / "preview.ppm")],
        capture_output=True, text=True, timeout=60,
    )
    if result.returncode or "CT preview ready: 45 native samples" not in result.stdout:
        raise AssertionError(f"CT-only preview failed: {result.stdout}\n{result.stderr}")
    if (root / ".cache").exists() or "Tree cache:" in result.stdout or "mode 5:" in result.stdout:
        raise AssertionError("CT-only preview unexpectedly computed topology")
    preview = (root / "preview.ppm").read_bytes()
    magic, size, maximum, pixels = preview.split(b"\n", 3)
    width, height = map(int, size.split())
    # Default layout (bottom panel at its minimum height, no selection).
    slice_top = int(174 + max(120, height - 332) * .59 + 8)
    slice_bottom = int(174 + max(120, height - 332))
    colors = set()
    for y in range(slice_top + 10, slice_bottom - 10):
        for x in range(30, int((width - 36) * .52) - 10):
            start = (y * width + x) * 3
            colors.add(pixels[start:start + 3])
    if magic != b"P6" or maximum != b"255" or len(colors) < 10:
        raise AssertionError("CT-only preview did not draw a nonempty native slice")
    print("PASS CT preview renders native slices without constructing a tree")
    for extra in (["--ct-preview", "--ct-analyze"],
                  ["--ct-preview", "--ct-continuous-measures"],
                  ["--ct-preview", "--select-node", "0"]):
        invalid = subprocess.run(
            [sys.argv[1], "--ct", "--ct-dir", directory, "--medical-mode", "trilinear", *extra],
            capture_output=True, text=True, timeout=10,
        )
        if invalid.returncode == 0:
            raise AssertionError(f"Conflicting preview options accepted: {extra}")
    result = subprocess.run(
        [sys.argv[1], "--ct", "--ct-dir", directory, "--medical-mode", "trilinear",
         "--frames", "3", "--select-node", "1", "--screenshot", str(root / "frame.ppm")],
        capture_output=True, text=True, timeout=60,
    )
    if result.returncode:
        raise AssertionError(f"Trilinear viewer failed: {result.stdout}\n{result.stderr}")
    if "45 voxels, 3 nodes, 2 edges" not in result.stdout:
        raise AssertionError(f"Full-domain trilinear UI result missing: {result.stdout}")
    if "CT preview rendered while topology pending" not in result.stdout:
        raise AssertionError(f"Trilinear build hid its CT preview: {result.stdout}")
    if "Continuous measures ready" in result.stdout:
        raise AssertionError("Default tree construction still waits for optional continuous measures")
    image = (root / "frame.ppm").read_bytes()
    if not image.startswith(b"P6") or len(image) < 10000:
        raise AssertionError("Trilinear graph UI did not produce a valid frame")
    print("PASS full-CT trilinear UI, node selection and an extremum outside organ labels")
    if "Tree cache: built and saved" not in result.stdout:
        raise AssertionError(f"Cold viewer did not save its tree: {result.stdout}")
    result = subprocess.run(
        [sys.argv[1], "--ct", "--ct-dir", directory, "--medical-mode", "trilinear",
         "--frames", "3", "--select-node", "1", "--screenshot", str(root / "cached.ppm")],
        capture_output=True, text=True, timeout=60,
    )
    if result.returncode or "Tree cache: hit" not in result.stdout or "45 voxels, 3 nodes, 2 edges" not in result.stdout:
        raise AssertionError(f"Warm viewer did not reuse persisted tree: {result.stdout}\n{result.stderr}")
    if not (root / "cached.ppm").read_bytes().startswith(b"P6"):
        raise AssertionError("Cached tree did not render a valid frame")
    result = subprocess.run(
        [sys.argv[1], "--ct", "--ct-dir", directory, "--medical-mode", "trilinear",
         "--ct-continuous-measures", "--frames", "3", "--select-node", "1"],
        capture_output=True, text=True, timeout=60,
    )
    if result.returncode or "Continuous measures ready" not in result.stdout:
        raise AssertionError(f"Optional continuous bounds failed: {result.stdout}\n{result.stderr}")
    print("PASS node exploration without continuous bounds and explicit optional computation")
    for extra, expected in [
        (["--roi-margin-mm", "0"], "8 voxels, 2 nodes, 1 edges"),
        (["--roi-margin-mm", "0", "--organ", "2"], "8 voxels, 2 nodes, 1 edges"),
        (["--full-ct", "--roi-margin-mm", "0"], "45 voxels, 3 nodes, 2 edges"),
    ]:
        result = subprocess.run(
            [sys.argv[1], "--ct", "--ct-dir", directory, "--medical-mode", "trilinear",
             "--frames", "3", "--select-node", "1", *extra],
            capture_output=True, text=True, timeout=60,
        )
        if result.returncode or expected not in result.stdout:
            raise AssertionError(f"ROI viewer failed for {extra}: {result.stdout}\n{result.stderr}")
    removed = subprocess.run(
        [sys.argv[1], "--ct", "--medical-mode", "reeb"],
        capture_output=True, text=True, timeout=10,
    )
    if removed.returncode == 0 or "removed from the medical viewer" not in removed.stderr:
        raise AssertionError("Removed Reeb medical mode was not rejected")
    write_volume(root / "volume-11.nii.gz", False)
    unlabeled = subprocess.run(
        [sys.argv[1], "--ct", "--ct-dir", directory, "--ct-case", "11",
         "--frames", "3", "--select-node", "1"], capture_output=True, text=True, timeout=60,
    )
    if unlabeled.returncode or "45 voxels, 3 nodes, 2 edges" not in unlabeled.stdout:
        raise AssertionError(f"Default native viewer requires annotations: {unlabeled.stdout}\n{unlabeled.stderr}")
    print("PASS default native trilinear workflow works on a CT without labels")
    # WP5 walk-through: suggestion -> subtree -> export -> reload.
    walk = subprocess.run(
        [sys.argv[1], "--ct", "--ct-dir", directory, "--ct-case", "11", "--frames", "3",
         "--select-suggestion", "1", "--export-subtree"], capture_output=True, text=True, timeout=60,
    )
    saved = [line for line in walk.stdout.splitlines() if line.startswith("Saved ")]
    if walk.returncode or "Suggested branch 1:" not in walk.stdout or not saved:
        raise AssertionError(f"Suggestion/export walk-through failed: {walk.stdout}\n{walk.stderr}")
    voxels, path = int(saved[0].split()[1]), pathlib.Path(saved[0].split(" to ", 1)[1])
    with gzip.open(path, "rb") as handle:
        mask = handle.read()[352:]
    if not path.with_suffix("").with_suffix(".json").exists() or sum(mask) != voxels or voxels == 0:
        raise AssertionError(f"Exported subtree does not reload: {path} {voxels} vs {sum(mask)}")
    print("PASS suggestion -> subtree -> export -> reload")

    other_modes = ("merge", "split", "contour")
    for mode in other_modes:
        for extra, voxels in [
            (["--roi-margin-mm", "0"], 8),
            (["--roi-margin-mm", "0", "--field", "height"], 8),
            (["--full-ct", "--roi-margin-mm", "0"], 45),
        ]:
            result = subprocess.run(
                [sys.argv[1], "--ct", "--ct-dir", directory, "--medical-mode", mode,
                 "--frames", "2", *extra], capture_output=True, text=True, timeout=60,
            )
            if result.returncode or f"{voxels} voxels," not in result.stdout:
                raise AssertionError(f"Rectangular {mode} failed for {extra}: {result.stdout}\n{result.stderr}")
            if "Analysis cache: built and saved" not in result.stdout:
                raise AssertionError(f"Cold {mode} did not save analysis: {result.stdout}\n{result.stderr}")
            warm = subprocess.run(
                [sys.argv[1], "--ct", "--ct-dir", directory, "--medical-mode", mode,
                 "--frames", "2", *extra], capture_output=True, text=True, timeout=60,
            )
            if warm.returncode or "Analysis cache: hit" not in warm.stdout or f"{voxels} voxels," not in warm.stdout:
                raise AssertionError(f"Warm {mode} did not reuse analysis: {warm.stdout}\n{warm.stderr}")
    (root / "volume").mkdir()
    (root / "segmentations").mkdir()
    write_volume(root / "volume" / "volume-8.nii", False, False)
    write_volume(root / "segmentations" / "segmentation-8.nii", True, False)
    result = subprocess.run(
        [sys.argv[1], "--ct", "--ct-dir", directory, "--medical-mode", "trilinear",
         "--organ", "2", "--roi-margin-mm", "0", "--frames", "3", "--select-node", "1"],
        capture_output=True, text=True, timeout=60,
    )
    if result.returncode or "12 voxels, 3 nodes, 2 edges" not in result.stdout:
        raise AssertionError(f"LiST liver/tumor box failed: {result.stdout}\n{result.stderr}")
    for mode in other_modes:
        result = subprocess.run(
            [sys.argv[1], "--ct", "--ct-dir", directory, "--medical-mode", mode,
             "--organ", "2", "--roi-margin-mm", "0", "--frames", "2"],
            capture_output=True, text=True, timeout=60,
        )
        if result.returncode or "12 voxels," not in result.stdout:
            raise AssertionError(f"LiST rectangular {mode} failed: {result.stdout}\n{result.stderr}")
    for mode in (*other_modes, "trilinear"):
        result = subprocess.run(
            [sys.argv[1], "--ct", "--ct-dir", directory, "--medical-mode", mode,
             "--organ", "2", "--roi-selected-label", "--roi-margin-mm", "0", "--frames", "2"],
            capture_output=True, text=True, timeout=60,
        )
        if result.returncode or "8 voxels," not in result.stdout:
            raise AssertionError(f"Local tumor {mode} failed: {result.stdout}\n{result.stderr}")
    for mode in ("merge", "split", "contour"):
        contrast = subprocess.run(
            [sys.argv[1], "--ct", "--ct-dir", directory, "--medical-mode", mode,
             "--field", "contrast", "--full-ct", "--frames", "2"],
            capture_output=True, text=True, timeout=60,
        )
        if contrast.returncode or "HU relative to surroundings" not in contrast.stdout:
            raise AssertionError(f"Local contrast {mode} failed: {contrast.stdout}\n{contrast.stderr}")
    # UI interaction now builds a tree for linked CT selection. Run it after the
    # independent preview/cold-cache checks so it cannot prepopulate their cache.
    write_volume(root / "volume" / "volume-9.nii", False, False)
    write_volume(root / "segmentations" / "segmentation-9.nii", True, False)
    explicit = subprocess.run(
        [sys.argv[1], "--ct", "--ct-dir", directory, "--ct-case", "9",
         "--medical-mode", "merge", "--frames", "2"],
        capture_output=True, text=True, timeout=60,
    )
    if explicit.returncode or "45 voxels," not in explicit.stdout:
        raise AssertionError(f"Explicit case CLI failed: {explicit.stdout}\n{explicit.stderr}")
    invalid_case = subprocess.run(
        [sys.argv[1], "--ct", "--ct-dir", directory, "--ct-case", "9oops"],
        capture_output=True, text=True, timeout=10,
    )
    if invalid_case.returncode == 0:
        raise AssertionError("Malformed case number silently selected a patient")
    if len(sys.argv) > 2:
        ui = subprocess.run([sys.argv[2], directory], capture_output=True, text=True, timeout=60)
        if ui.returncode:
            raise AssertionError(f"Medical guide/selection regression: {ui.stdout}\n{ui.stderr}")
        print(ui.stdout.strip())
    print("PASS organ-box selection, full CT override and LiST liver/tumor union")
    print("PASS rectangular HU/height/full-CT domains across all medical modes")
    print("PASS persistent tree cache reused across independent viewer processes")
    print("PASS persistent Mapper and TTK caches for HU, height and full CT")
