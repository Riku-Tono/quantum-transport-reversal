"""Check all 31 intervals in V with the compiled interval program."""
import argparse
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

here=Path(__file__).resolve().parent
ids=[560,600,640,660,680,700,720,740,760,770,780,790,800,805,810,815,
     820,825,830,835,840,845,850,855,860,870,880,890,900,920,940]

def need(ok,msg):
    if not ok:
        raise ArithmeticError(msg)

def cases():
    for i,j in zip(ids,ids[1:]+[1000]):
        step=16 if i<=760 or i>=900 else (12 if i==770 else 8)
        rate=(29000 if i==825 else 24000) if 800<=i<860 else 0
        caps=[999,45] if 820<=i<=840 else [999]
        yield i,j,step,rate,caps

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("exe", type=Path)
    p.add_argument("--jobs",type=int,default=3)
    p.add_argument("--only",type=int,nargs="+",help="run a subset of reference IDs")
    args=p.parse_args()
    exe=args.exe.resolve()
    def rows(s):
        return (here/s).read_text(encoding="ascii").splitlines()[1:]
    raw=rows("summary.csv")
    cells=rows("fields.csv")
    need([int(x.split(',')[0]) for x in raw]==ids and len(cells)==len(ids)*2048,"index")
    summary={i:list(map(int,row.split(','))) for i,row in zip(ids,raw)}
    U=[summary[i][1] for i in ids]
    need(U==sorted(set(U)) and U[0]>250000 and U[-1]<998000,"positions")
    inputs=list(cases())
    if args.only:
        inputs=[v for v in inputs if v[0] in args.only]
        need(len(inputs)==len(args.only),"requested subset")
    with TemporaryDirectory() as t:
        def compute(row):
            i,j,step,rate,caps=row
            k=ids.index(i)
            path=Path(t)/f"reference{i}.csv"
            path.write_text('\n'.join([raw[k]]+cells[2048*k:2048*(k+1)])+'\n',encoding="ascii")
            floor=0
            if j<=829:
                need(summary[j][1]<666197,"left segment")
                floor=summary[j][6]
            need(0<=rate<=29000 and caps[0]==999,"comparison")
            cmd=[str(exe),str(path),*map(str,[step,j,floor,rate,*caps])]
            res=subprocess.run(cmd,creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0),
                               capture_output=True,text=True)
            if res.returncode:
                raise RuntimeError((i,res.returncode,res.stdout,res.stderr))
            lines=res.stdout.splitlines()
            need(len(lines)==len(caps),"subchecks")
            remaining=999000
            for line,cap in zip(lines,caps):
                r=line.split()
                need(len(r)==11 and r[0]=="RESULT" and list(map(int,r[1:6]))==[i,j,step,rate,cap],"result")
                need(cap*1000>=remaining and 0<float(r[10])<1,"coverage")
                remaining=int(r[9])
                need(0<=remaining<=cap*1000,"remainder")
            need(remaining==0,"last subcheck")
            return lines
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            result=[]
            for lines in pool.map(compute,inputs):
                result.extend(lines)
                print(*lines,sep='\n',flush=True)
    print("PASS",len(inputs),"of",len(ids),"position intervals,",len(result),"peak checks,",
          "minimum reported positive bound",min(float(line.split()[-1]) for line in result))
if __name__=="__main__":
    main()
