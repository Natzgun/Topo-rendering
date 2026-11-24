"""WP0: the CLI rejects Mapper/Reeb for CT before any window is created."""
import subprocess
import sys

lab = sys.argv[1]


def run(*args):
    return subprocess.run([lab, *args], capture_output=True, text=True, timeout=20)


for mode in ("mapper", "reeb", "reeb-preview"):
    result = run("--ct", "--medical-mode", mode)
    if result.returncode == 0 or "removed from the medical viewer" not in result.stderr:
        raise AssertionError(f"--medical-mode {mode} was not rejected: {result.stdout}\n{result.stderr}")
unknown = run("--ct", "--medical-mode", "bogus")
if unknown.returncode == 0 or "Expected --medical-mode merge|split|contour|trilinear" not in unknown.stderr:
    raise AssertionError(f"Unknown mode message: {unknown.stderr}")
contrast = run("--ct", "--medical-mode", "trilinear", "--field", "contrast")
if contrast.returncode == 0 or "merge, split or contour" not in contrast.stderr:
    raise AssertionError(f"Local contrast message: {contrast.stderr}")
help_text = run("--help").stdout
if "--medical-mode merge|split|contour|trilinear" not in help_text or "--mode reeb|mapper|contour" not in help_text:
    raise AssertionError(f"Help must list medical and teaching modes separately:\n{help_text}")
orphan = run("--analysis-field", "field.nii.gz")
if orphan.returncode == 0 or "--analysis-field requires --ct or --ct-file" not in orphan.stderr:
    raise AssertionError(f"Analysis field without a CT: {orphan.stderr}")
# --organ with --ct-file is allowed: TotalSegmentator masks become label groups 1..6.
if "--ct-file CT.nii.gz" not in help_text or "--analysis-field FIELD.nii.gz" not in help_text:
    raise AssertionError(f"Help must document --ct-file and --analysis-field:\n{help_text}")
zero = run("--ct", "--select-suggestion", "0")
if zero.returncode == 0 or "--select-suggestion counts from 1" not in zero.stderr:
    raise AssertionError(f"Suggestion rank must be >= 1: {zero.stderr}")
lonely = run("--ct", "--export-subtree")
if lonely.returncode == 0 or "--export-subtree requires --select-suggestion or --select-node" not in lonely.stderr:
    raise AssertionError(f"Export without a selection: {lonely.stderr}")
merge = run("--ct", "--medical-mode", "merge", "--select-suggestion", "1")
if merge.returncode == 0 or "--select-suggestion requires the trilinear contour tree" not in merge.stderr:
    raise AssertionError(f"Suggestions need the trilinear tree: {merge.stderr}")
print("PASS medical CLI offers merge, split and trilinear only")
