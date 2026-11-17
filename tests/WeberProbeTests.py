"""Validate the queryable P0 diagnostic, including coordinates and identities."""
import re
import subprocess
import sys


def run(*arguments):
    return subprocess.run([sys.argv[1], *arguments], capture_output=True, text=True,
                          timeout=30)


result = run("--probe", ".75", "1", "1", "--probe", "3.25", "1", "1",
             "--probe", "1.25", "1", "1")
if result.returncode:
    raise AssertionError(result.stderr)
probes = [line for line in result.stdout.splitlines() if line.startswith("Probe ")]
if len(probes) != 3:
    raise AssertionError(result.stdout)
identities = []
for line in probes:
    match = re.search(r"; HU 3/4; region-kind (\d+); region-id (\d+); branch (\d+)"
                      r"; representative (\d+); TF-source -1; CPU exact; GPU not queried$", line)
    if not match:
        raise AssertionError(line)
    identities.append(match.groups())
if identities[0] == identities[1] or identities[0] != identities[2]:
    raise AssertionError("Disconnected contours merged or a single contour split")
if "local/original 0.75 1 1; patient-mm 0.75 1 1;" not in probes[0]:
    raise AssertionError("Native centers shifted")
for coordinates in (("nan", "1", "1"), ("1oops", "1", "1"), ("1", "1")):
    if run("--probe", *coordinates).returncode == 0:
        raise AssertionError(f"Malformed probe accepted: {coordinates}")
print("\n".join(probes))
print("PASS equal-HU distinct contours, same-contour control and native coordinates")
