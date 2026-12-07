"""Compile the authoritative AMS LaTeX source and check its cross-references."""
import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--engine", default="pdflatex")
parser.add_argument("--output", type=Path, default=Path("publication.pdf"))
options = parser.parse_args()
target = options.output.resolve()
environment = os.environ.copy()
environment["SOURCE_DATE_EPOCH"] = "1796601600"
environment["FORCE_SOURCE_DATE"] = "1"
with tempfile.TemporaryDirectory(prefix="ingleton-build-") as run:
    build = Path(run)
    command = [options.engine, "-halt-on-error", "-interaction=nonstopmode",
               "-output-directory", str(build), "-jobname", "manuscript", "manuscript.tex"]
    previous = None
    for _ in range(6):
        proc = subprocess.run(command, cwd=ROOT, env=environment, encoding="latin-1",
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if proc.returncode:
            raise SystemExit(proc.stdout)
        live = tuple((build / f"manuscript.{suffix}").read_bytes() for suffix in ("aux","out"))
        if live == previous:
            break
        previous = live
    else:
        raise SystemExit("Cross-reference files did not stabilize")
    log = (build / "manuscript.log").read_text(encoding="latin-1")
    problem = re.compile(r"undefined|multiply defined|Missing character|Overfull|Float too large",
                         re.IGNORECASE)
    for line in log.splitlines():
        if problem.search(line):
            raise SystemExit(line)
    shutil.copyfile(build / "manuscript.pdf", target)
    print("PASS: LaTeX cross-references converged; no undefined labels, missing glyphs, or overflow")
    print(next(line for line in log.splitlines() if line.startswith("Output written on ")).split("(")[-1])
