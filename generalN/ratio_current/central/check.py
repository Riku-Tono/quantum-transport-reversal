"""Rebuild the trial residual bounds at b=b_* and replay saved quadrature/cell data."""
import argparse
from fractions import Fraction as Q
from math import ceil, floor, isqrt
from pathlib import Path
import subprocess

base=Path(__file__).resolve().parent
S=10**6
N=2048
bl=Q(".2296348528949907")
bh=Q(".2296348528949908")

def need(ok,why):
    if not ok:raise ArithmeticError(why)

def sqrtup(x):
    need(x>=0,"sqrt")
    return Q(isqrt((x.numerator*10**24)//x.denominator)+1,10**12)

def neglog(x):
    """Nonnegative -log(x), with bounds from the positive atanh expansion."""
    z=(1-x)/(1+x)
    need(0<=z<Q(".61"),"log argument")
    z2=z*z
    y=Q(0)
    for k in range(99,0,-2): y=Q(1,k)+z2*y
    return 2*z*y,2*z*y+2*z**101/(101*(1-z2))

def expminus(x):
    t=Q(1)
    for k in range(220,0,-1):t=1+t*x/k
    return 1/t

def quadrature():
    def check(m,B,p,h,n,bound):
        e=expminus(Q(48,10)*Q(314159,100000)/h)
        total=2*m*e/(1-e)+4*B*expminus((1-p)*h*n)/(1-p)
        need(total<Q(bound),("trapezoid",float(total),bound))
    b=Q(23,100)
    for m,B,val in [(10**10,8000,"5e-10"),(2000,24,"1.5e-12"),
                    (4*10**11,22000,"1.4e-9"),(2*10**10,33000,"2.1e-9"),
                    (10**10,380,"2.5e-11"),(4*10**11,1010,"6.5e-11"),
                    (2*10**10,3800,"2.4e-10")]:
        check(m,B,2*b,Q(268,1000),224,val)
    for m,B,p,val in [(10**19,10**8,0,"1e-23"),(10**25,15*10**9,2*b,"1.1e-9"),
                    (4*10**19,7*10**6,2*b,"1e-12"),(4*10**19,10**4,3*b,"4.3e-7"),
                    (2000,5,b,"1e-20"),(10**25,3*10**8,2*b,"2.2e-11"),
                    (4*10**19,500,3*b,"2.2e-8")]:
        check(m,B,p,Q(151,1000),565,val)
    # Upper bound for the integral over the last three cells.
    e=Q(3,N)
    m=Q(".0086");n=Q(".055");Z=Q("1.8");L=Q("2.2");A=Q("1.85")
    v=Q("1.1");R=Q(".039")*Z
    need(e<Q(".039")**2 and e**77<(Q(".77")*m)**100 and
         e**54<(Q(".54")*n)**100,"end integrals")
    cost=m+4*Z*L*e+2*e+2*m*(R+e)+2*m*(v+1)*e+2*(Q("3.5")*Z+A)*e
    cost+=2*e*sqrtup(n)*Z+3*v*e*m+R*m+4*v*e*m+2*R*m+(3*sqrtup(A)*Z+v*A)*e
    cost+=16*m*Z**2*e+4*A*(Z**2+v**2*e)*e
    need(cost<Q(".12"),"terminal upper bound")

def endpoint(data):
    c=Q(data.split()[12])*10**9
    return floor(c)-2,ceil(c)+2

def inspect_row(trial,data,head,cells):
    f=list(map(int,trial.split()))
    i,U,d,k,r,iw=f[:6]
    need(540<=i<=990 and 0<=d<=8 and 0<=k<=4 and 1<=r<=4,"degrees")
    sz=d+1+2*k*r
    need(len(f)==6+6*sz and U!=500000 and 260000<U<979000,"trial cells")
    norms=[sum(map(abs,f[6+j*sz:6+(j+1)*sz])) for j in range(6)]
    p0=max(norms[:3]);p1=max(norms[3:])
    need(p0<435*10**15 and p1<887*10**15,("trial size",i,p0,p1))
    small=p0<=20*10**15 and p1<=100*10**15
    u=Q(U,S);x=Q(i,1000)
    nl,nh=neglog(u)
    need(2*bh*nh<neglog(x-Q(2,S))[0] and 2*bl*nl>=neglog(x)[1],"reference")
    A0=1+2*bl*u/(1-2*bl);A=1+2*bh*u/(1-2*bh)
    j0=Q(1,2)+2*bh*u*u/(2*(2-2*bh))
    I0=Q(iw,10**15)
    need(0<I0<Q("1.1") and 3*j0/A0+3*I0/A0**2<3,"trial amplitude")
    need(1+4*bh*u/(1-4*bh)<Q("3.5")**2,"fourth moment")
    xs=data.split()
    need(len(xs)==14 and list(map(int,xs[:2]))==[i,U],"sum index")
    zerr,rem,h0,h1,P,ilo,ihi,blo,bhi,lerr,v1,rad=map(Q,xs[2:])
    need(0<P<=13 and P<50*u and rem<Q(".002"),"sum norms")
    need(0<ilo<=ihi<Q("1.1") and 0<blo<=bhi<1 and abs(h0)<=h1<1,"sum bounds")
    need(max(abs(I0-ilo),abs(I0-ihi))<Q(".9e-8"),"I0")
    need(abs(v1)<1 and 0<=rad<Q("1e-9"),"endpoint rounding")
    a0,a1=endpoint(data)
    need(Q(a0,10**9)+Q("6e-10")<=v1-rad and
         Q(a1,10**9)-Q("6e-10")>=v1+rad,"endpoint interval")
    row=list(map(int,head.split(",")))
    need(len(row)==15 and row[:2]==[i,U] and row[-1]==iw,"head")
    need(row[2]<=S*A0<=S*A<=row[3] and 0<row[6]<1800**2 and
         0<row[7]<2200**2,"trial moments")
    need(-S<row[4]<=row[5]<=0 and row[13]<0 and 2*(I0-Q("1e-8"))/A>A/2 and
         A<Q("1.85"),"terminal signs")
    need(len(cells)==N,"number of cells")
    for pos,cell in enumerate(cells):
        t=list(map(int,cell.split(",")))
        need(len(t)==16 and t[:2]==[i,pos] and t[10]<=t[-1],"cell index")
        if pos>=N-3:
            need(t[7]<0 and max(abs(t[4]),abs(t[5]))<=1100000,"terminal cell")
        if pos<3:need(t[4]>0,"initial cell")
    E=sqrtup(zerr+Q("1e-23"))+Q("1e-8")
    R=sqrtup(lerr+(Q("2.2e-11") if small else Q("1.1e-9")))+Q("2e-7")
    need(E<Q(".001") and R<Q(".001"),("residuals",i,float(E),float(R)))
    delta=Q("1.2e-7") if small else Q("4e-5")
    gap=delta+Q("2.21")*E
    hmin=floor(S*max(Q(0),h0-gap));hmax=ceil(S*(h1+gap))
    return [i,U,*row[2:4],floor(S*(ilo-Q("1e-15"))),ceil(S*(ihi+Q("1e-15"))),
            hmin,hmax,floor(S*(blo-Q("1e-15"))),ceil(S*(bhi+Q("1e-15"))),
            *row[4:8],ceil(S*E),ceil(S*R),*row[8:14],-100000000,iw]

titles="t,U,Alo,Ahi,Ilo,Ihi,Hlo,Hhi,Blo,Bhi,z1lo,z1hi,z2hi,l2hi,Rhi,Rlhi,z0rlo,z0rhi,l0rlo,l0rhi,l1rlo,l1rhi,Slower,I0"
columns="t,i,Flo,Fhi,zlo,zhi,llo,lhi,z2hi,l2hi,Dlo,Bhi,TEhi,Qhi,Qrhi,Dhi"

def lines(p):
    return p.read_text(encoding="ascii").splitlines()

def run(exe,inp):
    return subprocess.run([str(exe.resolve())],input="\n".join(inp)+"\n",text=True,
        capture_output=True,check=True,creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0)).stdout.splitlines()

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source",type=Path,help="Folder of tID, sID and jID files, for initial assembly.")
    ap.add_argument("--output",type=Path,default=base,help="Certificate folder.")
    ap.add_argument("--sums",type=Path,help="Optional path to compiled sums.cpp")
    ap.add_argument("--joint",type=Path,help="Optional path to compiled joint.cpp")
    ap.add_argument("--build",action="store_true",help="Write tables to the output folder instead of comparing.")
    ap.add_argument("ids",nargs="*",type=int,help="Reference IDs when assembling data")
    args=ap.parse_args()
    quadrature()
    dest=args.output
    if args.source:
        ids=sorted(args.ids or [int(p.stem[1:]) for p in args.source.glob("j[0-9]*.txt")])
        def source(kind):
            return [r for i in ids for r in lines(args.source/(kind+str(i)+".txt"))]
        trials=source("t")
        need(ids==[int(r.split()[0]) for r in trials],"reference selection")
    else:
        need(not args.ids,"IDs require --source")
        trials=lines(dest/"trials.txt")
        ids=[int(r.split()[0]) for r in trials]
    need(ids and ids==sorted(set(ids)),"trial ordering")
    if args.sums:sums=run(args.sums,trials)
    elif args.source:sums=source("s")
    else:sums=lines(dest/"sums.txt")
    if args.joint or args.source:
        inp=[t+" %d %d"%endpoint(s) for t,s in zip(trials,sums)]
        raw=run(args.joint,inp) if args.joint else source("j")
        heads=raw[::N+1]
        cells=[r for j,r in enumerate(raw) if j%(N+1)]
    else:
        heads=lines(dest/"heads.csv")
        fields=lines(dest/"fields.csv")
        need(fields[0]==columns,"field names")
        cells=fields[1:]
    need(len(heads)==len(trials)==len(sums) and len(cells)==len(ids)*N,"table counts")
    rows=[inspect_row(t,s,h,cells[j*N:(j+1)*N]) for j,(t,s,h) in enumerate(zip(trials,sums,heads))]
    def store(name,records):
        path=dest/name
        if args.build:
            need(args.source or (args.sums and args.joint),"regeneration inputs")
            dest.mkdir(exist_ok=True,parents=True)
            path.write_text("\n".join(records)+"\n",encoding="ascii")
        else:need(lines(path)==records,("saved rows",name))
    store("summary.csv",[titles]+[",".join(map(str,v)) for v in rows])
    store("trials.txt",trials);store("sums.txt",sums)
    store("heads.csv",heads);store("fields.csv",[columns]+cells)
    print("PASS trial references",len(ids),"cells",len(cells),"max residuals",
          max(r[14] for r in rows),max(r[15] for r in rows),"unit 1e-6")
    print("quadrature:","recalculated" if args.sums else "saved",
          "field arrays:","recalculated" if args.joint else "saved")

if __name__=="__main__":main()
