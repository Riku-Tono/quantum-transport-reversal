"""Check the reported counts, numerical outputs and pulse construction."""
from multi import np,base,csv,U,mesh
from pathlib import Path
import re


def check(test,message):
    if not test:
        raise ArithmeticError(message)


def read(name):
    with (base/name).open(encoding="ascii") as f:
        return list(csv.DictReader(f))


def pulse_test():
    rng=np.random.default_rng(187)
    worst=0.
    for j in range(500):
        a,c = np.sort(rng.uniform(-24,0,2))
        r = np.linspace(a,c,21)
        h = rng.random(20)
        m = h@np.diff(r)
        l = h@np.diff(np.exp(r))
        v = l/np.expm1(m)
        check(a<=np.log(v)<=np.log(v)+m<=c,"control support")
        worst=max(worst,abs(v*(np.exp(m)-1)-l))
    print("500 pulse placements","max absolute mass difference",worst)


def main():
    c=read("corners.csv")
    check(len(c)==2**12 and len({r["pattern"] for r in c})==2**12,"corners")
    check(sum(float(r["min_signed_gradient"])>=0 for r in c)==1,"corner gradients")
    check(min(c,key=lambda r:float(r["H_minus_ref"]))["pattern"]=="111111110000","best corner")
    t=read("search.csv")
    for m,k in [(8,564),(16,380),(24,196)]:
        n = len(mesh(m))-1
        free = [r for r in t if int(r["cells"])==n and r["kind"]!="forced"]
        fixed = [r for r in t if int(r["cells"])==n and r["kind"]=="forced"]
        check(len(free)==k and len(fixed)==4*(n-1),("counts",n))
        check(all(r["final"]=="1"*m+"0"*(n-m) for r in free),("one kink",n))
        check(all(float(r["loss_minus_ref"])>0 for r in fixed),("forced gaps",n))
        for r in fixed:
            i=int(r["forced_i"])
            check(r["final"][i:i+2]=="01","forced pattern")
        p = min((r for r in fixed if r["power"]=="0"),key=lambda r:float(r["loss_minus_ref"]))
        check(p["final"]=="1"*(m-1)+"01"+"0"*(n-m-1),"candidate")
        print(n,"free",len(free),"forced",len(fixed),"minimum H increment",p["loss_minus_ref"])
    ref=read("refine.csv")
    check(len(ref)==68 and sum(float(r["difference"])<=0 for r in ref)==1,"coarse sign flip")
    alt=read("split.csv")
    check(len(alt)==12 and all(.79<float(r["gap_per_width_squared"])<.8 for r in alt),"aligned estimates")
    print("PASS numerical record checks")
    pulse_test()
    for md in base.glob("*.md"):
        for path in re.findall(r'\]\(([^)]+)\)',md.read_text(encoding="utf8")):
            check((base/path).is_file(),path)
    print("PASS links")


if __name__=="__main__":
    main()
