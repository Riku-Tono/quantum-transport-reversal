"""Check the one-breakpoint enclosures, optionally recomputing all finite sums."""
from pathlib import Path
import argparse
import os
import subprocess
import sys
from math import prod
import bounds
home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parents[2]/".codex_math_dependencies"))
from flint import arb as R, fmpq as Q, ctx
ctx.prec = 160
M=1000000
V=666197
RADIUS=39500
J0=V-RADIUS
J1=V+RADIUS

def need(x,s):
    if not x:
        raise ArithmeticError(s)

def trials(path):
    data={}
    for line in path.read_text("ascii").splitlines():
        seq=list(map(int,line.split()))
        u,d,k,l,n,h,m,g=seq[:8]
        need(80000<=u<=M and u not in data,("abscissa",u))
        need(0<=d<=11 and 1<=k<=4 and 1<=l<=5,"degree")
        need(0<h<=400 and 0<g<=400 and 0<n<=700 and 0<m<=300,"grid")
        cuts=sorted({0,u,M,M-u} if u<=760000 else {0,u,M})
        size=1+d+2*k*l
        co=seq[8:]
        need(len(co)==size*(len(cuts)-1),"length")
        for j in range(len(cuts)-1):
            row=co[j*size:(j+1)*size]
            need(sum(map(abs,row))<=32*10**15,("trial",u))
        data[u]=n,h,m,g
    return data

def trap(bound,h):
    return 2*R(bound)/((R("4.8")*R.pi()/h).exp()-1)

def tail(bound,gamma,n,h):
    c=1-R(gamma)
    return 4*bound*(-c*n*h).exp()/c

def enclosure(row,grid):
    u=int(row[0])
    n,h,m,g=grid
    h=R(h)/1000
    g=R(g)/1000
    err,endpoint,low,quad=map(R,row[1:5])
    need(err>0 and endpoint>0 and quad>0 and quad<13 and low>0,"finite sums")
    # S[x^(-2s)] <= S[P^2]/u^(2s).
    weight=quad/(R(u)/M)**R(".92")
    need(weight<31 and endpoint<1,"positive quadrature")
    z=trap("1e10",g)+tail(650,".46",m,g)
    j=trap("2000",g)+tail(24,".46",m,g)
    w=trap("4e11",g)+tail(3000,".46",m,g)
    residual=trap("1e19",h)+tail(600000,"0",n,h)
    eps=(err+residual).sqrt()+weight.sqrt()*z
    need(eps<R(".001"),"residual")
    direct=trap("3e19",h)+tail(30000,".46",n,h)+tail(750,".69",n,h)
    mass=trap(2000,h)+tail(2,".23",n,h)
    E=direct+(13+quad+endpoint)*mass+2*z+weight*(99*j+33*w)+17*eps
    if len(row)==6:
        need(R(row[5])>=low,"upper")
        return low-E,R(row[5])+E
    return low-E,None

def central(tab):
    # Normalize H by its exact double zero. Nodes are symmetric rational approximations
    # to the 16 Chebyshev roots on [-1,1] in the coordinate t=(10^6*u-V)/RADIUS.
    keys=sorted(u for u in tab if J0<u<J1)
    need(len(keys)==16 and all(2*V-u in keys for u in keys),"central nodes")
    nodes=[R(u-V)/RADIUS for u in keys]
    root=R(".66619729175655",R("1e-13"))
    weights=[]
    for i,u in enumerate(keys):
        lo,hi=tab[u]
        need(hi is not None and lo>0,"double zero quotient")
        factor=(R(u)/M-root)**2
        # Interpolate the quotient after subtracting 0.36.
        y=R((lo+hi)/2,(hi-lo)/2)/factor-R(".36")
        denom=prod(nodes[i]-v for j,v in enumerate(nodes) if i!=j)
        weights.append(y/denom)
    radius=R(80000)/RADIUS
    # Pair opposite roots to bound the nodal polynomial on the outer circle.
    circle=prod(radius**2-t**2 for t in nodes[:8])
    const=R(3000)/R(".079")**2 * radius/(radius-1)/circle
    N=4096
    lower=[]
    slopes=[]
    for i in range(N):
        t=R(-1+R(2*i+1)/N,R(1)/N)
        dif=[t-v for v in nodes]
        p=R(".36")+sum(w*prod(dif[:k]+dif[k+1:]) for k,w in enumerate(weights))
        lower.append((p-const*abs(prod(dif))).lower())
        if abs(t)<R(".02"):
            def pair(q):
                p,d=R(1),R(0)
                for z in q:
                    p,d=p*z,p+d*z
                return p,d
            omega,domega=pair(dif)
            der=sum(w*pair(dif[:k]+dif[k+1:])[1] for k,w in enumerate(weights))
            cap=abs(der)+const*(abs(domega)+abs(omega)/(radius-1))
            slopes.append((2*p-2*const*abs(omega)-R(".02")*cap).lower())
    result=min(lower)
    need(result>R(".33"),("central lower",result))
    need(min(slopes)>R(".5"),"central derivative")
    print("central nodes",len(keys),"subintervals",N,"H/(u-u*)^2 >",result.str(12))
    print("central derivative ratio on abs(t) <= .019 >",min(slopes).str(12))
    return result

def outer(tab):
    bounds=[]
    for keys in [sorted(u for u in tab if u<=J0),sorted(u for u in tab if u>=J1)]:
        for u,w in zip(keys,keys[1:]):
            distance=R(1+max(abs(u-V),abs(w-V)))/M
            h=tab[u][0]-R(".04")*distance**2
            k=tab[w][0]-R(".04")*distance**2
            need(h>0 and k>0,("anchor",u,w,h,k))
            delta=R(Q(w,u)).log()
            bound=2*((h.sqrt()+k.sqrt())/delta)**2
            need(bound>120,("chord",u,w,bound))
            bounds.append(bound)
    print("outer chords",len(bounds),"minimum admissible curvature cap",min(bounds).str(12))

def check(path,rows):
    bounds.derivative()
    bounds.quad()
    bounds.stationary()
    for k in (12,16):
        x=R(2)**(-k)
        primitive=sum(R(c)*x**R(q)/R(q) for c,q in (
            ("-1.2",".082"),("7",".31"),("80",".54"),("600",".77")))
        need(primitive<R("-2.7"),"left end")
    need((R(".666")*2**16)**R(".2296")*R("-.0001").exp()>R("11.5"),"stationary prefix")
    need(R(".667")*((R(".0001")/R(".2296")).exp()-1)<R(".0003"),"local break")
    need(abs(R(".666197291756451")-R(".66619729175655"))<R("1e-13") and
         abs(R(".666197291756648")-R(".66619729175655"))<R("1e-13"),"center bound")
    data=trials(path)
    tab={}
    for line in rows:
        row=line.split()
        u=int(row[0])
        need(u not in tab and len(row)==(6 if J0<u<J1 else 5),"sum fields")
        tab[u]=enclosure(row,data[u])
    need(set(tab)==set(data) and {80000,J0,J1,M}<=set(tab),"coverage")
    print("positive anchors",len(tab),"smallest lower",min(v[0] for v in tab.values()).str(12))
    central(tab)
    outer(tab)
    print("PASS H(F_u) >= 0.04 (u-u*)^2 at b_* over all breakpoints")

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run",type=Path,help="path to compiled sums.cpp")
    args=parser.parse_args()
    path=home/"trials.txt"
    if args.run:
        trials(path)
        with path.open('rb') as src:
            result=subprocess.run([str(args.run.resolve())],stdin=src,stdout=subprocess.PIPE,
                    creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0),check=True)
        rows=result.stdout.decode("ascii").splitlines()
    else:
        print("Replaying saved binary64 enclosures from sums.txt")
        rows=(home/"sums.txt").read_text("ascii").splitlines()
    check(path,rows)

if __name__=="__main__":
    main()
