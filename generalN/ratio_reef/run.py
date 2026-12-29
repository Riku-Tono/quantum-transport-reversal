"""Verify the 0.229 lower bound and the stationary-point comparisons.
See README.md for the analytical assumptions and saved finite sums.
"""
import argparse
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--central", type=Path, help="path to compiled central/check.cpp")
    parser.add_argument("--far", type=Path, help="path to compiled stationary/far.cpp")
    parser.add_argument("--jobs", type=int, default=2, help="number of simultaneous central checks")
    parser.add_argument("--quick", action="store_true", help="skip the two earlier dual certificates and row check")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("jobs must be positive")
    env = os.environ.copy()
    env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    deps = ROOT / ".codex_math_dependencies"
    if deps.is_dir():
        env["PYTHONPATH"] = os.pathsep.join([str(deps), env.get("PYTHONPATH", "")])
    def run(file, *params):
        print("\nChecking", file, *params, flush=True)
        cmd = [sys.executable, "-X", "utf8", "-B", "-u", str(HERE / file), *params]
        with subprocess.Popen(cmd, cwd=ROOT, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              encoding="utf-8", creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)) as proc:
            for line in proc.stdout:
                print(line, end="", flush=True)
            if proc.wait():
                raise SystemExit(proc.returncode)
    if not args.quick:
        run("../ratio_tide/positive/rowref.py")
        run("../ratio_swell/short/verify.py")
        run("../ratio_swell/short/verify.py", "--gap")
    run("../ratio_swell/stationary/window.py")
    run("lower/check.py")
    run("central/energy.py")
    if args.central:
        run("central/run.py", str(args.central.resolve()), "--jobs", str(args.jobs))
    run("slope.py")
    run("../ratio_swell/branch/verify.py")
    run("stationary/check.py")
    run("stationary/distance.py")
    run("stationary/far.py")
    run("stationary/extend.py")
    if args.far:
        print("\nChecking the additional terminal inequalities", flush=True)
        res = subprocess.run([str(args.far.resolve())], cwd=ROOT, env=env, capture_output=True,
                             encoding="utf-8", creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        print(res.stdout + res.stderr, flush=True)
        res.check_returncode()
    run("comparison/balanced.py")
    run("comparison/check.py")
    print("\nPASS requested checks. Saved quadrature, density and residual data used.")
    if args.quick:
        print("Skipped prior row and dual certificates.")
    if not args.central:
        print("Skipped central C++ calculation. Supply --central with the executable to include it.")
    if not args.far:
        print("Skipped terminal C++ calculation. Supply --far with the executable to include it.")

if __name__ == "__main__":
    main()
