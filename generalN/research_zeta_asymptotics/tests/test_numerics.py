"""Independent dense and exact checks of the finite lattice and generated tables."""
from pathlib import Path
import sys
import csv
from xml.etree import ElementTree

import mpmath as mp

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / 'src'))
from direct import lattice, check, A, Q, ctx
from expansion import rational, BETAS


def dense(n, b):
    """No scaled powers, convolution, reflection, CG, or triangular prefix sums."""
    t = [mp.mpf(0)] + [mp.mpf(j)**(-b) for j in range(1,n+1)]
    B = t[:0:-1]
    R = mp.fsum(v*v for v in B)
    L = mp.matrix(n-1)
    for i in range(n-1):
        for j in range(n-1):
            L[i,j] = (mp.fsum(t[abs(i-k)]**2 for k in range(n)) if i==j else -t[abs(i-j)]**2)
    u = list(mp.lu_solve(L, mp.matrix([int(i==0)-z**2/R for i,z in enumerate(B[:-1])])))+[0]
    v = list(mp.lu_solve(L, mp.matrix([1-n*z**2/R for z in B[:-1]])))+[0]
    total = mp.mpf(0)
    for i in range(n):
        for j in range(i+1,n):
            w = t[j-i]*mp.fsum((2*k-i-j)*t[abs(k-i)]*t[abs(k-j)] for k in range(n))
            total += 2*w*(u[i]-u[j])*(v[i]-v[j])
            total += (2/R)*(j-i)*t[j-i]*B[i]*B[j]*(v[i]-v[j]+n*(u[i]-u[j]))
    return total/n**(1+b)


def main():
    mp.mp.dps = 100
    for n in (2,3,16,33):
        x,_ = lattice(n,Q(0),55)
        check(x.overlaps(A(Q(n-1,n))), ("beta zero",n))
    neg = Q(-219673476029993885669491262632073866530535977493646549692996962481323527006503,
             44867903892453900622755698566429098704839048565653790870162788486543714174681)
    x,_ = lattice(13,Q(1),65)
    check(x.overlaps(A(neg/169)), "beta one N=14")
    print("PASS exact reference cases")
    with (BASE/'results'/'direct.csv').open(encoding='utf-8') as f:
        data = list(csv.DictReader(f))
    count, worst = 0, mp.mpf(0)
    for row in data:
        if int(row["n"]) not in (15,16,31,32):
            continue
        ref = dense(int(row["n"]),mp.mpf(row["beta"]))
        ball = A(row['C_ball'])
        diff = abs(ref-mp.mpf(ball.mid().str(62,radius=False)))
        worst = max(diff,worst)
        check(diff < mp.mpf('1e-37'), "dense")
        count += 1
    check(count==16,"sample count")
    print("PASS 16 independent dense checks, maximum difference",mp.nstr(worst,6))
    ctx.dps = 90
    for s in [Q(2,5), Q(9192,10000), Q(1), Q(6,5)]:
        for n in [2,32,1024]:
            direct = sum((A(j)**(-A(s)) for j in range(1,n+1)),A(0))
            closed = A(n+1).digamma()-A(1).digamma() if s==1 else A(s).zeta()-A(s).zeta(A(n+1))
            check(direct.overlaps(closed), ("Hurwitz",n,s))
    print("PASS 12 power-sum identities including s=1")
    with (BASE/'results'/'comparison.csv').open(encoding='utf-8') as f:
        comp = list(csv.DictReader(f))
    check(len(comp)==len(data)==64,"rows")
    for s in BETAS:
        check([int(r['n']) for r in comp if r['series']=='n' and r['beta']==s]==[2**k for k in range(4,12)],s)
    check([int(r['sites_N']) for r in comp if r['series']=='N']==[2**k for k in range(4,12)],"N progression")
    def read(name):
        with (BASE/'results'/name).open(encoding='utf-8') as f:
            return list(csv.DictReader(f))
    endpoints = read("third_zero.csv")
    check(len(endpoints)==2 and [int(r["beta_numerator"]) for r in endpoints] ==
          [1756465071294765,1756465071294767] and
          all(int(r["beta_denominator"])==10**16 for r in endpoints), "A3 bracket")
    check(A(endpoints[0]["third_ball"]) < 0 < A(endpoints[1]["third_ball"]), "A3 signs")
    critical = read("third_critical.csv")
    check(len(critical)==1 and A("1.9494856899") < A(critical[0]["A3_ball"]) <
          A("1.9494856902"), "A3 at beta_*")
    cursor = 0
    for row in read("third_unique.csv"):
        a,b = int(row["lower_milli"]),int(row["upper_milli"])
        check(a==cursor and a<b,"A3 panel continuity")
        if b<=140:
            check(row["function"]=="S" and A(row["max"])<0,"A3 low interval")
        else:
            check(a>=140 and row["function"]=="S'" and A(row["min"])>A("1.87"),"A3 derivative")
        cursor=b
    check(cursor==230,"A3 coverage")
    print("PASS A3 bracket, critical interval, uniqueness panels")
    rows = read("pole_lattice.csv")
    check([(r["beta"],int(r["n"])) for r in rows] ==
          [(b,n) for b in ("6/25","1/4","13/50") for n in (32,128,512,2048)],"pole grid")
    for row in rows:
        n = int(row["n"])
        num, den = map(int,row["beta"].split("/"))
        b = A(Q(num,den))
        # B(t+1,t) = B(t,t)/2, independently of the code evaluating D.
        t = 1-b
        D = (1-2*b)**4 * t.gamma()**2 / ((2*t).gamma()*t)
        m2 = A(n).digamma() - A(1).digamma() + A(1)/n if num*4==den else (
            A(n)**(4*b-1)*((4*b).zeta()-(4*b).zeta(A(n+1))))
        check(A(row["M2"]).overlaps(m2),"pole power sum")
        v = A(row["C_n"])
        check((v+D*m2).overlaps(A(row["C_n_plus_D_M2"])),"pole regular part")
        if num*4 == den:
            check((v+D*A(n).log()).overlaps(A(row["C_n_plus_D_log_n_if_quarter"])),"pole constant")
    tail = (BASE/"results"/"pole.txt").read_text(encoding="utf-8").strip().splitlines()[-3:]
    d0, r0, c0 = [A(line[line.index("["):]) for line in tail]
    check((r0-d0*A.const_euler()).overlaps(c0) and
          A("2.144413") < c0 < A("2.144415"),"constant term range")
    print("PASS 12 near-pole power sums and constant term")
    root = ElementTree.parse(BASE/'figures'/'errors.svg').getroot()
    check(len(root.findall("{*}circle"))==32,"chart")
    print("PASS CSV and SVG structure")


if __name__ == "__main__":
    main()
