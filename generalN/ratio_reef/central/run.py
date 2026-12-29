"""Replay the central-profile estimate. Always check the exit status of every job."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import tempfile
import subprocess
import time

base=Path(__file__).resolve().parents[1]/"lower"
def lines(file):
    return (base/file).read_text(encoding='ascii').splitlines()[1:]

def verify(exe, ids, jobs, step):
    raw=lines('summary.csv')
    src=lines('fields.csv')
    up=lines('upper.csv')
    if not (len(src)==len(up)==46*2048 and len(raw)==46):
        raise ValueError("reference count")
    with tempfile.TemporaryDirectory() as folder:
        def check(i):
            j=i-54
            if j not in range(46):raise ValueError(i)
            block=[raw[j]]
            for k in range(j*2048,(j+1)*2048):
                head,hi=up[k].rsplit(',',1)
                if not src[k].startswith(head+','):raise ValueError('bad index')
                block.append(src[k]+','+hi)
            name=Path(folder)/f'input{i}.csv'
            name.write_text('\n'.join(block)+'\n',encoding='ascii')
            pitch=step or (8 if 62<=i<=69 else 16)
            ret=subprocess.run([str(exe),str(name),str(pitch)],capture_output=True,text=True,
                               creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
            if ret.returncode:raise RuntimeError((i,ret.returncode,ret.stdout,ret.stderr))
            r=ret.stdout.split()
            if len(r)!=6 or r[:2]!=['RESULT',str(i)]:raise ValueError(r)
            print(' '.join(r),'pitch',pitch,flush=True)
            return (float(r[5]),i)
        with ThreadPoolExecutor(jobs) as pool:
            bounds=list(pool.map(check,ids))
        print('minimum, index',min(bounds),'cases',len(bounds),flush=True)
        if any(not value>0.0151 for value,i in bounds):
            raise ArithmeticError([t for t in bounds if not t[0]>0.0151])

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe',type=Path)
    parser.add_argument('ids',type=int,nargs='*')
    parser.add_argument('--jobs',type=int,default=2)
    parser.add_argument('--step',type=int,choices=(4,8,16,32),default=0)
    a=parser.parse_args()
    verify(a.exe.resolve(),a.ids or range(54,100),a.jobs,a.step)
