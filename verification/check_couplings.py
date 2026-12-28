"""Recheck the power-law and general-coupling results on a disposable copy."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1] / "generalN"
FLAGS = subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0

# Each script checks its own inequalities. Also require the expected completion
# message, and compare the inputs to the final convexity calculation with fresh output.
POWER = [
    ("general_coupling/audit/check.py", "PASS 45 rational large-exit comparisons", None),
    ("research_zeta_asymptotics/tests/test_numerics.py", "PASS CSV and SVG structure", None),
    ("beta_positivity/verify.py", "PASS all checks", None),
    ("research_zeta_asymptotics/src/pole.py", "PASS (1-4b)*K < -1/1000", None),
]
RATIO = [
    ("ratio_threshold/finite/row.py", "b=23/100 c=613/1000 L>=2048", None),
    ("ratio_threshold/finite/finite.py", "b=23/100 c=613/1000 n=16384..32768", None),
    ("ratio_break/finite/verify.py", "n 1048576 .. 16777216 boxes 342", None),
    ("ratio_break/large/rows.py", "PASS rows for n >= 65536", None),
    ("ratio_wave/positive/rows_plus.py", "PASS rows for n >= 65536", None),
    ("ratio_wave/positive/shift.py", "PASS shift constants", None),
    ("ratio_wave/positive/triangle.py", "PASS all suffix bounds", None),
    ("ratio_wave/positive/triangle.py --plus", "PASS all suffix bounds", None),
    ("ratio_wave/positive/verify.py", "b 9/40 n >= 16777216 boxes 1238", None),
    ("ratio_wave/positive/verify.py --plus", "b 61/271 n >= 16777216 boxes 2612", None),
    ("ratio_wave/cap/verify.py", "automatic cap through n = 24368348", None),
    ("ratio_wave/upper/verify.py", "PASS bracket and finite signs", "results.txt"),
    ("ratio_wave/variation/verify.py --saved", "PASS positive derivative at the root", "results.txt"),
    ("ratio_wave/variation/verify.py --saved --left", "PASS left derivative", "left_results.txt"),
    ("ratio_wave/variation/verify.py --saved --right", "PASS right derivative", "right_results.txt"),
    ("ratio_wave/variation/convexity.py",
     "PASS finite upper at u=.666197292 and b=.229634852894990941689", None),
]


def run(folder, command, expected, record):
    script, *args = command.split()
    path = folder / "generalN" / script
    output = subprocess.check_output(
        [sys.executable, "-E", "-X", "utf8", "-B", "-u", path, *args],
        cwd=folder, text=True, encoding="utf-8", creationflags=FLAGS,
        env={**os.environ, "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"},
    )
    if expected not in output:
        raise ValueError(f"Missing {expected!r} in {command}\n{output}")
    if record:
        saved = path.with_name(record).read_text(encoding="utf-8-sig")
        if output.splitlines() != saved.splitlines():
            raise ValueError(f"{command} differs from {record}\n{output}")
    if script == "general_coupling/audit/check.py":
        original = ROOT / "general_coupling/audit/results.csv"
        if original.read_text(encoding="utf-8") != path.with_name("results.csv").read_text(encoding="utf-8"):
            raise ValueError("Rational coefficient table differs")
    for line in output.splitlines():
        if line.startswith("PASS") or expected in line:
            print(" ", line, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", choices=("power", "ratio", "all"), default="all")
    args = parser.parse_args()
    if not __debug__ or sys.flags.optimize:
        parser.error("Keep assertions enabled. Do not use -O or -OO.")
    jobs = {"power": POWER, "ratio": RATIO, "all": POWER + RATIO}[args.group]
    with tempfile.TemporaryDirectory(prefix="qtr-coeff-") as tmp:
        folder = Path(tmp)
        shutil.copytree(ROOT, folder / "generalN", ignore=shutil.ignore_patterns("__pycache__", "*.np[yz]"))
        for i, job in enumerate(jobs, 1):
            print(f"[{i}/{len(jobs)}] {job[0]}", flush=True)
            run(folder, *job)
    print(f"PASS {len(jobs)} coupling checks")


if __name__ == "__main__":
    main()
