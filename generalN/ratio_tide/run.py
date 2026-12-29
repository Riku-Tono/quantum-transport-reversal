"""Replay saved certificates. The optional --quick mode skips long row and dual checks."""
from pathlib import Path
from argparse import ArgumentParser
import os
import subprocess
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--quick",action="store_true")
    args=parser.parse_args()
    env=os.environ.copy()
    deps=ROOT/'.codex_math_dependencies'
    if deps.is_dir():
        env['PYTHONPATH']=os.pathsep.join([str(deps),env.get("PYTHONPATH","")])
    env.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    tasks=["global/check.py","branch/check.py","upper/certify_tide.py",
           "upper/stationarity.py","upper/audit.py","lower/slope.py","cap/check.py","moment/check.py"]
    if not args.quick:
        for group,solver in [('lower','lower'),('positive','cap')]:
            tasks.extend([group+'/'+f+'.py' for f in ('rowref','triangle','check_triangle')])
            tasks.append(solver+'/verify.py')
    print('mode', 'quick, row and dual certificates skipped' if args.quick else 'all, including row and dual certificates',flush=True)
    for script in tasks:
        print('Running',script,flush=True)
        with subprocess.Popen([sys.executable,'-X','utf8','-B','-u',str(HERE/script)],
                              cwd=ROOT,env=env,encoding='utf-8',stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT,creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0)) as child:
            for line in child.stdout:
                print(line,end='',flush=True)
            if child.wait():
                raise SystemExit(child.returncode)
    print('PASS',len(tasks),'programs, using saved quadrature data')
if __name__=='__main__':
    main()
