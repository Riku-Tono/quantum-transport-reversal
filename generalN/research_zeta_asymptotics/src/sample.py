"""Compute all direct enclosures. Run this once before compare.py."""
from csv import writer
from pathlib import Path
from direct import lattice, check, A, Q, BASE, ctx
from expansion import BETAS, rational

def main():
    out = BASE/'results'
    out.mkdir(exist_ok=True)
    with (out/'direct.csv').open("w", encoding='utf-8', newline='') as f:
        w = writer(f,lineterminator="\n")
        w.writerow(["beta","series","sites_N","n","precision","C_ball","residual_sum","repeat_ball"])
        for s in BETAS:
            b = rational(s)
            ns = [("n",2**k) for k in range(4,12)]
            if s == "0.22980327732852945":
                ns += [("N",2**k-1) for k in range(4,12)]
            for kind,n in ns:
                v,err = lattice(n,b,55)
                check(v.rad() < A('1e-34'), (s,n,"radius",v))
                vs = v.str(47)
                es = err.str(5)
                if n in (16,128,512,2048,127,511):
                    other,_ = lattice(n,b,90)
                    check(other.overlaps(v) and other.rad() < A('1e-69'), (s,n,"precision",v,other))
                    repeat = other.str(78)
                else:
                    repeat = ""
                w.writerow([s,kind,n+1,n,55,vs,es,repeat])
                f.flush()
                print(s,n,vs,flush=True)
    print("PASS direct enclosures and repeated precision checks")


if __name__ == "__main__":
    main()
