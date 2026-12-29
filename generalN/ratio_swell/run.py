"""Check the new bounds. See README.md for dependencies and reused proof data."""
import os, sys, subprocess
from argparse import ArgumentParser
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--quick",action="store_true",help="omit row/cut checks and moment comparison")
    p.add_argument("--stationary",type=Path,help="path to compiled stationary/check.cpp")
    a=p.parse_args()
    env=os.environ.copy()
    deps=ROOT/'.codex_math_dependencies'
    if deps.is_dir():env['PYTHONPATH']=os.pathsep.join([str(deps),env.get("PYTHONPATH","")])
    env.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    def run(cmd,title):
        print("Running",title,flush=True)
        with subprocess.Popen(cmd,cwd=ROOT,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                encoding="utf-8",creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0)) as job:
            for line in job.stdout:print(line,end='',flush=True)
            if job.wait():raise SystemExit(job.returncode)
    if a.stationary:
        run([str(a.stationary.resolve())],"stationary/check.cpp")
    else:
        print("C++ interval check omitted. Use --stationary with the compiled checker.")
    tasks=["branch/verify.py","global/verify.py","short/near.py","lower/slope.py","lower/slope.py --extend","lower/check.py","lower/check_extension.py","stationary/window.py"]
    if not a.quick:
        tasks+=["lower/rowref.py","lower/triangle.py","lower/check_triangle.py","lower/verify.py","lower/extend.py",
                "short/verify.py","short/verify.py --gap","../ratio_tide/moment/check.py","short/moment.py"]
    for spec in tasks:
        f,*args=spec.split()
        run([sys.executable,"-X","utf8","-B","-u",str(HERE/f),*args],spec)
    print("PASS",len(tasks),"Python checks. Prior quadrature and sensitivity data reused.")
if __name__=="__main__":main()
