"""Replay certificate checks without regenerating witnesses or quadrature files."""
from pathlib import Path
import argparse
import os
import subprocess
import sys

BASE = Path(__file__).resolve().parent
ROOT = BASE.parents[1]
programs = {}
programs["finite"] = [(BASE.parent / d, ()) for d in (
    "ratio_threshold/finite/row.py", "ratio_threshold/finite/finite.py",
    "ratio_break/finite/verify.py", "ratio_break/finite/crosscheck.py")]
for name, flags in (("227", ()), ("plus", ("--plus",))):
    programs[name] = [(BASE / d, flags) for d in (
        "positive/rowref.py", "row/triangle.py", "row/check_triangle.py",
        "positive/verify.py", "positive/crosscheck.py", "positive/check_bonus.py")]
programs["pairs"] = [(BASE / "positive/check_pairs.py", ())]
programs["cap"] = [(BASE / d, ()) for d in (
    "caprow/rowref.py", "caprow/triangle.py", "caprow/check_triangle.py",
    "cap/verify.py", "cap/crosscheck.py", "cap/check_bonus.py")]
programs["sign"] = [(BASE / d, ()) for d in ("sensitivity/verify.py", "sensitivity/check.py")]
programs["upper"] = [(BASE / "upper" / d, ()) for d in (
    "location.py", "certify.py", "sizes.py", "audit.py")]
programs["constants"] = [(BASE / d, ()) for d in (
    "upper/cutoff.py", "sensitivity/rate.py", "sensitivity/lower.py")]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", choices=list(programs), action="append")
    parser.add_argument("--list", action="store_true", help="show commands without running")
    args = parser.parse_args()
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONUTF8="1")
    local = ROOT / ".codex_math_dependencies"
    if local.is_dir():
        env["PYTHONPATH"] = os.pathsep.join(filter(None,(str(local),env.get("PYTHONPATH"))))
    count = 0
    for name in dict.fromkeys(args.group or programs):
        for source, flags in programs[name]:
            if not source.is_file():
                raise FileNotFoundError(source)
            print(name, "python -B", source.relative_to(ROOT).as_posix(), *flags, flush=True)
            if not args.list:
                result = subprocess.run([sys.executable, "-B", str(source), *flags],
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                               cwd=ROOT, env=env, creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
                print(result.stdout.decode("utf-8", errors="replace"), end="", flush=True)
                if result.stderr:
                    print(result.stderr.decode("utf-8", errors="replace"), file=sys.stderr, end="", flush=True)
                result.check_returncode()
            count += 1
    if not args.list:
        print("PASS", count, "programs. Upper certificate uses saved quadrature sums.")

if __name__ == "__main__":
    main()
