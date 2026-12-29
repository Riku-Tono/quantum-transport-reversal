"""Replay the ratio_peak checks without regenerating saved dual weights or quadrature sums."""
from pathlib import Path
import argparse
import os
import subprocess
import sys

BASE = Path(__file__).resolve().parent
ROOT = BASE.parents[1]
programs = {
    "positive": ["rowref", "triangle", "check_triangle", "audit", "verify"],
    "slope": ["check"],
    "upper": ["curve", "verify_peak", "compare"],
    "stationary": ["check", "tail", "extend"],
    "global": ["recompute", "check", "amplitude"],
}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", action="append", choices=list(programs))
    parser.add_argument("--list", action="store_true")
    args=parser.parse_args()
    env=dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONUTF8="1")
    local=ROOT/".codex_math_dependencies"
    if local.is_dir():
        env["PYTHONPATH"]=os.pathsep.join(filter(None,(str(local),env.get("PYTHONPATH"))))
    count=0
    for group in dict.fromkeys(args.group or programs):
        for test in programs[group]:
            src=BASE/group/(test+".py")
            if not src.is_file():
                raise FileNotFoundError(src)
            print("python -B",src.relative_to(ROOT).as_posix(),flush=True)
            if not args.list:
                with subprocess.Popen(
                    [sys.executable,"-B","-X","utf8","-u",str(src)],
                    cwd=ROOT,env=env,creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0),
                    stdout=subprocess.PIPE,stderr=subprocess.STDOUT,encoding="utf-8",
                ) as proc:
                    for line in proc.stdout:
                        print(line,end="",flush=True)
                    if proc.wait():
                        raise subprocess.CalledProcessError(proc.returncode,proc.args)
            count+=1
    if not args.list:
        print("PASS",count,"programs. Upper checks use saved quadrature sums.")

if __name__=="__main__":
    main()
