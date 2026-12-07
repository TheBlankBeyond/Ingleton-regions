"""Run the preserved mathematical certificates and corroboration checks."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--exploratory-grid", action="store_true")
parser.add_argument("--lean", type=Path, help="path to the optional Lean 4.3 executable")
options = parser.parse_args()

def run(name, *args):
    script = ROOT / name
    subprocess.run([sys.executable, "-B", str(script), *map(str, args)], cwd=script.parent,
                   check=True, env=os.environ.copy())
    print("PASS", name, flush=True)

for script in ("witness_check.py", "benchmark.py", "anchor_inertia.py",
               "score_obstruction.py", "biased_midpoint_certificate.py"):
    run("v2/" + script)
with tempfile.TemporaryDirectory(prefix="ingleton-checks-") as directory:
    with zipfile.ZipFile(ROOT / "inputs/intrinsic-candidates.zip") as archive:
        for entry in archive.namelist():
            if Path(entry).name != entry or not entry.endswith("-intrinsic.jsonl"):
                raise ValueError(f"Unexpected input {entry}")
        archive.extractall(directory)
    run("v2/verify_candidates.py", *sorted(Path(directory).glob("*-intrinsic.jsonl")))
for script in ("midpoint_certificate.py", "tilt_global_crosscheck.py",
               "open_positive_certificate.py", "offcenter_certificate.py"):
    run("v1/" + script)
run("checks/independent_check.py")
run("checks/decimal_check.py")
if options.exploratory_grid:
    run("checks/witness_grid.py")
if options.lean:
    for script in ("Rectangles.lean", "WeightedCovariance.lean"):
        subprocess.run([str(options.lean.resolve()), str(ROOT / "lean" / script)], check=True)
        print("PASS limited Lean", script, flush=True)
