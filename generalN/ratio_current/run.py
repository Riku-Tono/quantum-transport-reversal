"""Replay the certificates for b_sup=b_* and the separate stationary-point bounds."""
from pathlib import Path
import argparse
import os
import subprocess
import sys

here=Path(__file__).resolve().parent
root=here.parents[1]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--central",required=True,type=Path,help="compiled central/verify.cpp")
    p.add_argument("--far",required=True,type=Path,help="compiled far/check.cpp")
    p.add_argument("--depth",required=True,type=Path,help="compiled far/depth.cpp")
    p.add_argument("--jobs",type=int,default=3)
    p.add_argument("--quick",action="store_true",help="smoke test only, one position and no full short certificates")
    p.add_argument("--sums",type=Path,help="also regenerate central/sums.txt")
    p.add_argument("--joint",type=Path,help="also regenerate central/fields.csv")
    p.add_argument("--rows",type=Path,help="also recompute the near row intervals")
    p.add_argument("--audit",action="store_true",help="include the second triangle implementation")
    a=p.parse_args()
    if a.jobs<=0:p.error("--jobs must be positive")
    env=os.environ.copy()
    env.update(OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1",PYTHONUTF8="1")
    if (root/".codex_math_dependencies").is_dir():
        env["PYTHONPATH"]=os.pathsep.join([str(root/".codex_math_dependencies"),env.get("PYTHONPATH","")])
    def call(name,*args):
        print("\nChecking",name,flush=True)
        out=[]
        cmd=([sys.executable,"-X","utf8","-B","-u",str(here/name)] if isinstance(name,str)
             else [str(name.resolve())])
        cmd.extend(map(str,args))
        with subprocess.Popen(cmd,cwd=root,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                  encoding="utf8",creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0)) as child:
            for line in child.stdout:
                print(line,end="",flush=True)
                out.append(line.rstrip())
            if child.wait():raise SystemExit(child.returncode)
        return out
    if not a.quick:
        call("short/rowref.py")
        call("short/triangle.py")
        if a.audit:call("short/check_triangle.py")
        call("short/verify.py")
        call("short/verify.py","--gap")
    call("short/check.py")
    call("../ratio_swell/stationary/window.py")
    call(a.far)
    call(a.depth)
    call("central/check.py",*(["--sums",a.sums.resolve()] if a.sums else []),
                            *(["--joint",a.joint.resolve()] if a.joint else []))
    call("central/energy.py")
    call("../ratio_reef/comparison/balanced.py")
    near=call("near/verify.py",*([a.rows.resolve()] if a.rows else []))
    call("near/distance.py")
    call("../ratio_crest/upper/cutoff.py")
    central=call("central/run.py",a.central.resolve(),"--jobs",a.jobs,*(["--only","825"] if a.quick else []))
    if not a.quick:
        from gap import check
        check(near,central)
    print("\nPASS", "smoke test only" if a.quick else "current chapter, with the cited earlier lemmas")
    print("Recomputed sums, fields, rows, second triangle:",bool(a.sums),bool(a.joint),bool(a.rows),bool(a.audit and not a.quick))
    if not (a.sums and a.joint and a.rows):print("Saved data used for optional checks shown as False.")
if __name__=="__main__":
    main()
