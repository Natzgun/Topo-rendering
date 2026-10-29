"""Exercise the native trilinear analysis and branch UI on an unmasked CT box."""
import gzip
import pathlib
import struct
import subprocess
import sys
import tempfile


def write_volume(path, labels):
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
                values.append(int(x == 1 and y == 1 and z == 1) if labels else
                              100 * int(x in (1, 3) and y == 1 and z == 1))
    with gzip.open(path, "wb") as output:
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
         "--frames", "3", "--select-node", "1", "--screenshot", str(root / "frame.ppm")],
        capture_output=True, text=True, timeout=60,
    )
    if result.returncode:
        raise AssertionError(f"Trilinear viewer failed: {result.stdout}\n{result.stderr}")
    if "45 voxels, 3 nodes, 2 edges" not in result.stdout:
        raise AssertionError(f"Full-domain trilinear UI result missing: {result.stdout}")
    image = (root / "frame.ppm").read_bytes()
    if not image.startswith(b"P6") or len(image) < 10000:
        raise AssertionError("Trilinear branch UI did not produce a valid frame")
    print("PASS full-CT trilinear UI, branch selection and an extremum outside organ labels")
