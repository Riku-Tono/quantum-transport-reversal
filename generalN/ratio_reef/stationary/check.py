"""Verify all one-breakpoint derivative signs from saved enclosed sums."""
from fractions import Fraction as Q
from pathlib import Path
import argparse
import math
import os
import subprocess
import sys

home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parents[2]/'.codex_math_dependencies'))
from flint import arb as R, ctx
ctx.prec=130
M=300000000
N=52
K=150
SCALE=10**15
L=Q(38,10)
H=Q(9,1000)
RES=Q(4,10**6)

def need(a,msg):
    if not a:
        raise ArithmeticError(msg)

def rr(x):
    return R(x.numerator)/x.denominator

def lebesgue():
    # Fourier derivative bound on the unit circle, plus node displacement.
    m=8192
    angles=[R.pi()*(2*j+1)/(2*N) for j in range(N)]
    x=[a.cos() for a in angles]
    w=[a.sin()/N for a in angles]
    cap=R(0)
    for k in range(m//2+1):
        t=R.pi()*k/m
        y=t.cos()
        v=abs((N*t).cos())*sum(b/abs(y-j) for j,b in zip(x,w))
        cap=max(cap,v.upper())
    cap=cap/(1-R(139)*R.pi()/(2*m))
    need(cap<R("3.6"),cap)
    need((1-x[0]**2).sqrt()>R(".03"),'first angle')
    need(cap/(1-cap*139*R("0.0000013")/R(".029"))<rr(L),'Lebesgue')
    print('Ideal interpolation norm <',cap.str(9),' rounded bound',float(L))
    return x

def inputs():
    trials={}
    for line in (home/'trials.txt').read_text('ascii').splitlines():
        u,*d=map(int,line.split())
        need(0<u<M and 2*u!=M and len(d)==K and u not in trials,('row',u))
        for j in range(0,K,25):
            need(sum(map(abs,d[j:j+25]))<=128*SCALE,('size',u))
        trials[u]=d
    return trials

def coef(a,b,rows,trials,ideal):
    need(len(rows)==8*K and b-a>=800000,('basis',a,b,b-a))
    for j in range(0,K,25):
        need(sum(abs(rows[r*K+i]) for r in range(8) for i in range(j,j+25))<=128*SCALE,
             ('coefficient cap',a))
    left,right=next((l,r) for l,r in [(0,M//3),(M//3,M//2),(M//2,M)] if l<a<b<r)
    need(100*(b-a)<=42*min(a+b-2*left,2*right-a-b),('ellipse',a))
    ids=sorted((u for u in trials if a<u<b),reverse=True)
    need(len(ids)==N,('nodes',a,len(ids)))
    for u,x in zip(ids,ideal):
        p=2*u-a-b
        q=b-a
        need(abs(R(p)/q-x)<R('1.3e-6'),('rounding',u))
        # T_j(p/q) q^j
        f=[1,p]
        for _ in range(2,8):
            f.append(2*p*f[-1]-q*q*f[-2])
        v=[t*q**(7-j) for j,t in enumerate(f)]
        delta=[abs(sum(k*c for k,c in zip(v,rows[i::K]))-d*q**7)
               for i,d in enumerate(trials[u])]
        for j in range(0,K,25):
            need(sum(delta[j:j+25])<=10000*q**7,('polynomial rounding',u))
    return ids

def data(lines):
    tab={}
    for row in lines:
        i,e,w,y,q=row.split()
        u=int(i)
        e,w,y,q=map(Q,(e,w,y,q))
        need(u not in tab and 0<=e<Q('0.001') and 0<=w<Q('0.001')
             and abs(y)<2 and 0<q<14,('finite sums',u))
        # Outward square root in exact integers.
        def up(x):
            return Q(math.isqrt((x.numerator*10**30)//x.denominator)+1,10**15)
        tab[u]=(up(e)+RES,up(w)+RES,y)
    return tab

def bernstein(a,b,ids,tab,sign):
    # Integer candidate only. Every subsequent inequality is rational.
    import numpy as np
    deg=6
    def basis(t):
        return [math.comb(deg,k)*t**k*(1-t)**(deg-k) for k in range(deg+1)]
    t=[basis(Q(u-a,b-a)) for u in ids]
    y=[sign*tab[u][2] for u in ids]
    p=np.linalg.lstsq(np.array(t,dtype=float),np.array(y,dtype=float),rcond=None)[0]
    p=[Q(round(10**10*float(v)),10**10) for v in p]
    err=max(abs(sum(x*z for x,z in zip(row,p))-v) for row,v in zip(t,y))
    return min(p)-L*(err+H)-Q(1,10**6)

def direct(tab,u,v):
    e,w,y=tab[u]
    need(e<Q('.01') and w<Q('.01') and v>=u,'direct residual')
    return -y-H-87*e-14*w-Q(120000,229)*Q(v-u,u)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',type=Path,help='recompute finite sums with compiled sums.cpp')
    args=parser.parse_args()
    trials=inputs()
    ideal=lebesgue()
    if args.run:
        with (home/'trials.txt').open('rb') as src:
            r=subprocess.run([str(args.run.resolve())],stdin=src,stdout=subprocess.PIPE,check=True,
                    creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        rows=r.stdout.decode('ascii').splitlines()
    else:
        rows=(home/'sums.txt').read_text('ascii').splitlines()
        print('Reusing finite sums. The bounds include discretization and rounding errors.')
    tab=data(rows)
    need(set(tab)==set(trials),'sums do not match trials')
    cover=[]
    done=set()
    for line in (home/'basis.txt').read_text('ascii').splitlines():
        a,b,*d=map(int,line.split())
        ids=coef(a,b,d,trials,ideal)
        need(not done.intersection(ids),'duplicate block')
        done.update(ids)
        z=L*max(tab[u][0] for u in ids)+Q('1e-15')
        w=L*max(tab[u][1] for u in ids)+Q('1e-15')
        need(z<Q('.01') and w<Q('.01'),('residual bound',a,z,w))
        sign=1 if a>200000000 else -1
        margin=bernstein(a,b,ids,tab,sign)-87*z-14*w
        print(f'{a/M:.9f} to {b/M:.9f} sign {sign:+d} margin {float(margin):.7f}')
        need(margin>0,('interpolation margin',a))
        cover.append((a,b,sign,margin))
    margins=[]
    for a,b in [(M//3,M//3),(M//2,M//2)]:
        left=max(v for u,v,s,_ in cover if v<a)
        right=min(u for u,v,s,_ in cover if u>b)
        ids=sorted(u for u in trials if left<=u<=right)
        need(ids[0]==left and ids[-1]==right,'gap endpoints')
        for u,v in zip(ids,ids[1:]):
            margin=direct(tab,u,v)
            need(margin>0,('gap margin',u,v,float(margin)))
            margins.append(margin)
        done.update(ids)
        cover.append((left,right,-1,min(margins)))
    need(set(tab)==done,'coverage of samples')
    for x,y,sgn in [(3000000,188009100,-1),(211709100,299400000,1)]:
        current=x
        for a,b,s,_ in sorted(cover):
            if s!=sgn:continue
            need(a==current and b>a,('cover',a,current))
            current=b
        need(current==y,('end',current,y))
    print('Bridge intervals',len(margins),'minimum margin',float(min(margins)))
    print('PASS',len(trials),'nodes,',len(cover)-2,'interpolations')
    print('S(F_u,u) < 0 for 0.01 <= u <= 0.626697 and > 0 for 0.705697 <= u <= 0.998')

if __name__=='__main__':
    main()
