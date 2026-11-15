"""Parse actual session artifacts, not hand-built serialization fixtures."""
import csv
import json
import pathlib
import subprocess
import sys
import tempfile

with tempfile.TemporaryDirectory(prefix="medical-study-") as directory:
    subprocess.run([sys.argv[1], directory], check=True, timeout=30)
    folders = list(pathlib.Path(directory).iterdir())
    assert len(folders) == 1 and folders[0].name.startswith("study-")
    root = folders[0]
    data = json.loads((root / "results.json").read_text())
    with (root / "results.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    records = data["records"]
    assert data["schema"] == "medical-study-v1" and data["connectivity"] == 6
    assert len(records) == len(rows) == 3
    assert records[0]["coverage_full"] == 1 and records[0]["outside_samples"] == 1
    assert records[1]["dice_full"] == 1 and records[1]["outside_samples"] == 0
    assert records[2]["purity"] is None and records[2]["elapsed_seconds"] is None
    assert rows[2]["purity"] == "" and rows[2]["elapsed_seconds"] == ""
    assert records[0]["notes"] == '=1+1,"quoted"\nline'
    assert rows[0]["notes"] == "'=1+1,\"quoted\"\nline"
    assert records[0]["trial"] == rows[0]["trial"] == 'test,"trial"'
    assert records[0]["seed_original"] == [1, 1, 1]
    assert records[0]["selection_runs"] == [[21, 1], [23, 1], [36, 1]]
    assert records[2]["region_ids"] == [2, 4]
    assert len(records[0]["source_sha256"]) == 64
    subprocess.run([sys.argv[1], directory], check=True, timeout=30)
    assert len(list(pathlib.Path(directory).iterdir())) == 2  # Never overwrite.
print("PASS parseable CSV/JSON sessions, nulls, escaping, mask runs and unique exports")
