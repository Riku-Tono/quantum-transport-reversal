"""Recheck the power-law and general-coupling results on a disposable copy."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1] / "generalN"
FLAGS = subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0

# Require each script's completion marker and compare selected enclosures
# with the records used as inputs by later calculations.
POWER = [
    ("general_coupling/audit/check.py", "PASS 45 rational large-exit comparisons", None),
    ("research_zeta_asymptotics/tests/test_numerics.py", "PASS CSV and SVG structure", None),
    ("beta_positivity/verify.py", "PASS all checks", None),
    ("research_zeta_asymptotics/src/pole.py", "PASS (1-4b)*K < -1/1000", None),
]
FINITE = [
    ("ratio_threshold/finite/row.py", "b=23/100 c=613/1000 L>=2048", None),
    ("ratio_threshold/finite/finite.py", "b=23/100 c=613/1000 n=16384..32768", None),
    ("ratio_break/finite/verify.py", "n 1048576 .. 16777216 boxes 342", None),
    ("ratio_break/finite/crosscheck.py", "closed coverage 500500/500500 ordered unit boxes", None),
]
WAVE = [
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
TRANSFER = [
    ("ratio_crest/caprow/rowref.py", "PASS rows for n >= 65536", None),
    ("ratio_crest/caprow/triangle.py", "PASS all suffix bounds", None),
    ("ratio_crest/caprow/check_triangle.py", "PASS sampled direct cell sums", None),
    ("ratio_crest/cap/verify.py", "PASS H > 1/1000", None),
    ("ratio_crest/cap/crosscheck.py", "PASS", None),
    ("ratio_crest/cap/check_bonus.py", "PASS short-range coefficient audit", None),
    ("ratio_crest/upper/cutoff.py", "PASS tau >= 180", None),
    ("ratio_crest/sensitivity/rate.py", "PASS coefficient 4e-5", None),
    ("ratio_crest/sensitivity/lower.py", "PASS", None),
]
BREAKPOINT = [
    ("ratio_surf/upper/verify.py", "PASS primary enclosure and transfer", "first.txt"),
    ("ratio_surf/upper/refine.py", "PASS branch and finite signs", "results.txt"),
    ("ratio_crest/upper/location.py", "PASS 0.666197291683", None),
    ("ratio_crest/upper/certify.py", "minimum on J", "results.txt"),
    ("ratio_crest/sensitivity/check.py", "PASS transfer estimates", None),
]
POSITIVE = [
    ("ratio_peak/positive/rowref.py", "PASS rows for n >= 65536", None),
    ("ratio_peak/positive/triangle.py", "PASS all suffix bounds", None),
    ("ratio_peak/positive/check_triangle.py", "suffix tests 887172", None),
    ("ratio_peak/positive/audit.py", "PASS files 21 boxes 19887 empty 33", None),
    ("ratio_peak/positive/verify.py", "PASS 20 [980, 1000]", None),
]
PEAK = [
    ("ratio_peak/slope/check.py", "PASS", None),
    ("ratio_peak/upper/curve.py", "slope from v 18 682.70825", None),
    ("ratio_peak/upper/verify_peak.py", "PASS explicit finite signs and upper bound", "results.txt"),
    ("ratio_peak/upper/compare.py", "PASS Bdot, Tdot, mass and X2 at 6453 outer points", None),
    ("ratio_peak/stationary/check.py", "PASS", None),
    ("ratio_peak/stationary/tail.py", "PASS", None),
    ("ratio_peak/stationary/extend.py", "PASS", None),
    ("ratio_peak/global/recompute.py", "PASS all 8187 density rows regenerated, exact match", None),
    ("ratio_peak/global/check.py", "PASS stationary exclusion, coercivity, mountain-pass height", None),
    ("ratio_peak/global/amplitude.py", "PASS amplitude at R = 2^-16 and three-point test", None),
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
    if script == "ratio_peak/positive/verify.py":
        # The final column is elapsed time. Check coverage instead of that column.
        rows = [line.split() for line in output.splitlines() if line.startswith("PASS ")]
        if ([int(row[1]) for row in rows] != list(range(21))
                or sum(int(row[5]) for row in rows) != 19887):
            raise ValueError("Incomplete replay of the 21 certificate files")
    return [line for line in output.splitlines() if line.startswith("PASS") or expected in line]


def run_batch(name, jobs):
    # Separate working trees keep the three independent batches isolated.
    with tempfile.TemporaryDirectory(prefix="qtr-coeff-") as tmp:
        folder = Path(tmp)
        shutil.copytree(ROOT, folder / "generalN", ignore=shutil.ignore_patterns("__pycache__", "*.np[yz]"))
        for i, job in enumerate(jobs, 1):
            print(f"[{name} {i}/{len(jobs)}] {job[0]}", flush=True)
            for line in run(folder, *job):
                print(" ", line, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", choices=("power", "ratio", "peak", "all"), default="all")
    parser.add_argument("--jobs", type=int, choices=(1, 2, 3), default=3,
                        help="maximum number of simultaneous batches (default 3)")
    args = parser.parse_args()
    if not __debug__ or sys.flags.optimize:
        parser.error("Keep assertions enabled. Do not use -O or -OO.")
    batches = {}
    if args.group != "power":
        batches["positive"] = POSITIVE
        batches["bounds"] = BREAKPOINT + TRANSFER + PEAK
    other = POWER if args.group in ("power", "all") else []
    if args.group != "power":
        other = other + FINITE
        if args.group != "peak":
            other += WAVE
    batches["earlier"] = other
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(run_batch, name, jobs) for name, jobs in batches.items()]
        for future in futures:
            future.result()
    print(f"PASS {sum(map(len, batches.values()))} coupling checks")


if __name__ == "__main__":
    main()
