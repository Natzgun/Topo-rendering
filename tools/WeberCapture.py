"""Preserve the existing real medical-UI fixture as small PNG evidence.

Run with the same graphics wrapper as GPU tests, e.g.:
prime-run python3 tools/WeberCapture.py --build build --output out/weber
No dataset download or alternate renderer is involved.
"""
import argparse
import hashlib
import json
import os
import pathlib
import struct
import subprocess
import sys
import tempfile
import zlib


def png_from_ppm(path):
    magic, dimensions, maximum, pixels = path.read_bytes().split(b"\n", 3)
    width, height = map(int, dimensions.split())
    if magic != b"P6" or maximum != b"255" or len(pixels) != width * height * 3:
        raise ValueError(f"Invalid screenshot: {path}")

    def chunk(kind, data):
        return (struct.pack(">I", len(data)) + kind + data
                + struct.pack(">I", zlib.crc32(kind + data) & 0xFFFFFFFF))

    rows = b"".join(b"\0" + pixels[y * width * 3:(y + 1) * width * 3]
                    for y in range(height))
    output = path.with_suffix(".png")
    output.write_bytes(b"\x89PNG\r\n\x1a\n"
                       + chunk(b"IHDR", struct.pack(">2I5B", width, height, 8, 2, 0, 0, 0))
                       + chunk(b"IDAT", zlib.compress(rows))
                       + chunk(b"IEND", b""))
    return output, (width, height), pixels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=pathlib.Path, default=pathlib.Path("build"))
    parser.add_argument("--output", type=pathlib.Path, default=pathlib.Path("out/weber"))
    args = parser.parse_args()
    root = pathlib.Path(__file__).resolve().parents[1]
    build = args.build.resolve()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    command = [sys.executable, str(root / "tests/TrilinearViewerSmoke.py"),
               str(build / "topology_lab"), str(build / "medical_ui_tests")]
    captures = []
    reference_slice = None
    # Never accept a stale image from an earlier run as current evidence.
    with tempfile.TemporaryDirectory(prefix="capture-", dir=output) as fresh:
        result = subprocess.run(command, text=True, capture_output=True,
                                env={**os.environ, "TOPOLOGY_WEBER_CAPTURE_DIR": fresh},
                                timeout=180)
        (output / "run.log").write_text(result.stdout + result.stderr)
        if result.returncode:
            raise RuntimeError(f"Medical UI fixture failed; see {output / 'run.log'}")
        for name in ("a-red-b-transparent", "a-transparent-b-blue"):
            image, size, pixels = png_from_ppm(pathlib.Path(fresh) / f"{name}.ppm")
            width, height = size
            left = int((width - 36) * .52)
            content = max(120, height - 405)
            red = blue = 0
            for y in range(200, int(174 + content * .59 - 26)):
                for x in range(20, left):
                    r, g, b = pixels[(y * width + x) * 3:(y * width + x) * 3 + 3]
                    red += r > 60 and r > 2 * g and r > 2 * b
                    blue += b > 60 and b > 2 * r and b > 2 * g
            if ((name.startswith("a-red") and (red < 500 or blue > 10))
                    or (name.startswith("a-transparent") and (blue < 500 or red > 10))):
                raise AssertionError(f"Wrong unselected DVR material appearance: {name}, red={red}, blue={blue}")
            ct = b"".join(pixels[(y * width + 12) * 3:(y * width + 12 + left) * 3]
                          for y in range(int(174 + content * .59 + 8), int(174 + content)))
            if reference_slice is not None and reference_slice != ct:
                raise AssertionError("Local material change modified the reference CT slice")
            reference_slice = ct
            captures.append({"file": image.name, "size": size,
                             "red_dvr_pixels": red, "blue_dvr_pixels": blue,
                             "sha256": hashlib.sha256(image.read_bytes()).hexdigest()})
            image.replace(output / image.name)
        for name in ("local-tf-editor", "grouped-local-tf"):
            image, size, _ = png_from_ppm(pathlib.Path(fresh) / f"{name}.ppm")
            captures.append({"file": image.name, "size": size,
                             "purpose": "rendered versus saved local TF and tree-linked HU preview",
                             "hierarchy": "persistence, grouped" if name.startswith("grouped") else "persistence, ungrouped",
                             "sha256": hashlib.sha256(image.read_bytes()).hexdigest()})
            image.replace(output / image.name)
    values = [100 * int(x in (1, 3) and y == 1 and z == 1)
              for z in range(3) for y in range(3) for x in range(5)]
    try:
        gpu = subprocess.run(["nvidia-smi", "--query-gpu=name,driver_version,memory.total",
                              "--format=csv"], text=True, capture_output=True, check=False).stdout.strip()
    except FileNotFoundError:
        gpu = "nvidia-smi unavailable; record graphics device separately"
    def git_output(*arguments):
        try:
            return subprocess.check_output(["git", *arguments], cwd=root, text=True,
                                           stderr=subprocess.DEVNULL).strip()
        except (FileNotFoundError, subprocess.CalledProcessError):
            return "unavailable"

    report = {
        "status": "synthetic UI/material evidence, not complete Weber acceptance",
        "commit": git_output("rev-parse", "HEAD"),
        "working_tree": git_output("status", "--short"),
        "command": command, "gpu_inventory": gpu,
        "field": {"dimensions": [5, 3, 3], "box": [[0, 0, 0], [4, 2, 2]],
                  "index_offset": [0, 0, 0], "interpolant": "trilinear",
                  "encoding": "native scalar array, x fastest, little-endian float32",
                  "sha256": hashlib.sha256(struct.pack("<45f", *values)).hexdigest()},
        "probes": {"A": [.75, 1, 1], "B": [3.25, 1, 1], "HU": 75,
                   "ui_seeds": [[1, 1, 1], [3, 1, 1]]},
        "appearance": {"selection": False, "guides": False, "band": False,
                       "applies_to": ["a-red-b-transparent.png", "a-transparent-b-blue.png"],
                       "hierarchy": "persistence, ungrouped",
                       "step_voxels": .5, "profile": "anatomical, adaptive quality disabled for capture",
                       "extinction_per_mm": .5, "other_branch_extinction": 0},
        "captures": captures,
        "limits": ["synthetic fixture only", "no cancellation tubes",
                   "no manual human walkthrough", "not a performance benchmark"],
    }
    (output / "manifest.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"PASS preserved {len(captures)} medical-UI captures and manifest in {output}")


if __name__ == "__main__":
    main()
