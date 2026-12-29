"""Assemble or replay the one-breakpoint checks.  No use of numerical fitting."""
from pathlib import Path
from fractions import Fraction as Q
import argparse
import math
import subprocess
import sys
from itertools import chain

base=Path(__file__).resolve().parent
S=10**6
N=2048
b=Q(229,1000)
q=1-b
s=b*2
a=1-s
delta=Q(1,1024)
def need(ok,msg):
    if not ok: raise ArithmeticError(msg)
def floor(x):
    return math.floor(S*x)
def ceil(x):
    return math.ceil(S*x)
def sqrtup(x):
    return Q(math.isqrt((x.numerator*10**24)//x.denominator)+1,10**12)
def powdown(x,p):
    m=int(1.e12*float(x)**float(p))
    while Q(m,10**12)**p.denominator>x**p.numerator:m-=1
    while Q(m+1,10**12)**p.denominator<=x**p.numerator:m+=1
    return Q(m,10**12)
def expminus(x):
    # Positive exponential series.
    t=Q(1)
    for k in range(220,0,-1):
        t=1+t*x/k
    return 1/t
def quadrature():
    def check(m,B,p,h,n,bound):
        e=expminus(Q(48,10)*Q(314159,100000)/h)
        total=2*m*e/(1-e)+4*B*expminus((1-p)*h*n)/(1-p)
        need(total<Q(bound),('trapezoid',float(total)))
    for m,B,val in [(10**10,8000,'1.1e-9'),(2000,24,'3.2e-12'),(4*10**11,22000,'3e-9'),(2*10**10,33000,'4.4e-9')]:
        check(m,B,s,Q(268,1000),218,val)
    for m,B,p,val in [(10**19,10**8,0,'1e-23'),(10**25,15*10**9,s,'2.2e-9'),
                     (4*10**19,7*10**6,s,'1e-11'),(4*10**19,10**4,3*b,'6e-7'),
                     (2000,2,b,'1e-20'),(2000,5,b,'1e-20')]:
        check(m,B,p,Q(151,1000),555,val)
    e=Q(3,N);m=Q(".0085");n=Q(".054");Z=Q("1.74");L=Q("2.2");A=Q("1.85")
    v=Q("1.1");R=Q(".039")*Z
    need(e<Q(".039")**2 and (powdown(e,q)+Q("1e-12"))/q<m and
         (powdown(e,a)+Q("1e-12"))/a<n,"terminal integrals")
    cost=m+4*Z*L*e+2*e+2*m*(R+e)+2*m*(v+1)*e+2*(Q("3.46")*Z+A)*e
    cost+=2*e*sqrtup(n)*Z+3*v*e*m+R*m+4*v*e*m+2*R*m+(3*sqrtup(A)*Z+v*A)*e
    cost+=16*m*Z**2*e+4*A*(Z**2+v**2*e)*e
    need(cost<Q(".11"),"terminal upper bound")
def endpoint(i,t):
    return (math.floor(Q(t[12])*10**9)-2,math.ceil(Q(t[12])*10**9)+2)
def firstcell(u,A,j,I0,summary,rows):
    # A lower bound for the integral of D_trial over [0,delta].
    raw=list(map(int,summary.split(',')))
    fields=[[int(t) for t in x.split(',')] for x in rows]
    need(len(fields)==N and all(len(row)==15 and row[:2]==[raw[0],i] for i,row in enumerate(fields)),'cell ids')
    need(min(x[4] for x in fields)>-2*S and raw[5]<=0,'z')
    need(max(x[5] for x in fields[-2:])<0 and raw[4]>-S,'endpoint')
    need(raw[8]>-S and raw[9]<4*S and raw[10]<0,'regular')
    need(min(x[4] for x in fields[:2])>2*S,'origin')
    need(raw[6]<1740**2 and raw[7]<2200**2 and all(max(abs(row[4]),abs(row[5]))<=1100000 for row in fields[-3:]),"terminal norm")
    need(all(row[7]<0 for row in fields[-3:]) and raw[13]<0 and min(x[4] for x in fields[:3])>0,"terminal signs")
    need(2*(I0-Q("1e-8"))/A>A/2 and A<Q("1.85"),"terminal compensation")
    # First-cell lower bound is valid for every smaller r by F(r)>=F(delta).
    need(powdown(u/delta,s)/A+Q(raw[8],S)>2,'origin minimum')
    Z=sqrtup(Q(raw[6],S));L=sqrtup(Q(raw[7],S))
    def mom(k):
        x=powdown(u/delta,b*k)
        return delta*x/(1-b*k)
    m1,m2,m3,m4=[mom(k)+Q(1,10**12) for k in range(1,5)]
    positive=4*j/A*mom(3)
    principal=-4*I0/(A*A)*m4+2*Q(raw[10],S)*m2
    cross=8*Z*L*m2
    total=2/q+6*delta
    negative=total*(2+4*Q(raw[6],S))*m1
    # E: fixed d, fixed t, and fixed w.
    negE=(24*delta*Z+6*Z+20*delta)*m1+4*delta*m3/A
    return floor(positive+principal-cross-negative-negE)
def convert(trial,data,line,rows):
    f=list(map(int,trial.split()))
    i,U,d,k,r,iw=f[:6]
    need(i in range(54,100) and d<=8 and k<=4 and r<=4,'trial degrees')
    sz=d+1+2*k*r
    need(len(f)==6+6*sz and (U!=500000 and 260000<U<979000),'trial cells')
    for m in range(6):
        vals=f[6+m*sz:6+(m+1)*sz]
        need(sum(map(abs,vals))<(435 if m<3 else 887)*10**15,'trial norm')
    u=Q(U,S)
    need(Q(i,100)**s.denominator>=u**s.numerator>(Q(i,100)-Q(1,S))**s.denominator,'prefix')
    A=1+s*u/a
    j=Q(1,2)+s*u*u/(2*(2-s))
    I0=Q(iw,10**15)
    need(0<I0<Q('1.1') and 887+3*j/A+3*I0/A**2<890,'adjoint trial size')
    need(1+2*s*u/(1-2*s)<Q('3.46')**2,'fourth moment')
    xx=data.split()
    need(len(xx)==14 and list(map(int,xx[:2]))==[i,U],'sums')
    zerr,rem,h0,h1,p,ilo,ihi,blo,bhi,lerr,v1,rad=map(Q,xx[2:])
    need(0<p<=13 and p<50*u and rem<Q('0.002'),'sum norms')
    need(0<ilo<=ihi<Q('1.1') and 0<blo<=bhi<=1 and h0<=h1<1,'sum bounds')
    need(max(abs(I0-ilo),abs(I0-ihi))<Q('0.9e-8'),'I0')
    need(abs(v1)<1 and 0<=rad<Q('1e-9'),'endpoint rounding')
    a0,a1=endpoint(i,xx)
    need(Q(a0,10**9)+Q('1.2e-9')<=v1-rad and Q(a1,10**9)-Q('1.2e-9')>=v1+rad,'endpoint interval')
    row=list(map(int,line.split(',')))
    need(len(row)==15 and row[:2]==[i,U] and row[-1]==iw,'fields')
    need(row[2]<=S*A<=row[3] and 0<row[6]<6*S and 0<row[7]<10*S,'trial bounds')
    E=sqrtup(zerr+Q('1e-23'))+Q('1e-7')
    R=sqrtup(lerr+Q('2.2e-9'))+Q('1e-6')
    need(E<Q('0.0001') and R<Q('0.001'),'residuals')
    gap=Q('0.00015')+5*E
    hmin=floor(h0-gap);hmax=ceil(h1+gap)
    need(hmin>0,'positive reference')
    Slower=firstcell(u,A,j,I0,line,rows)
    return [i,U,*row[2:4],floor(ilo-Q('1e-15')),ceil(ihi+Q('1e-15')),hmin,hmax,
            floor(blo-Q('1e-15')),ceil(bhi+Q('1e-15')),*row[4:8],ceil(E),ceil(R),*row[8:14],Slower,iw]
titles='t,U,Alo,Ahi,Ilo,Ihi,Hlo,Hhi,Blo,Bhi,z1lo,z1hi,z2hi,l2hi,Rhi,Rlhi,z0rlo,z0rhi,l0rlo,l0rhi,l1rlo,l1rhi,Slower,I0'
columns='t,i,Flo,Fhi,zlo,zhi,llo,lhi,z2hi,l2hi,Dlo,Bhi,TEhi,Qhi,Qrhi'
def lines(p):return p.read_text('ascii').splitlines()
def run(exe,inp):
    return subprocess.run([str(Path(exe).resolve())],input='\n'.join(inp)+'\n',text=True,capture_output=True,check=True,
             creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0)).stdout.splitlines()
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--sums',help='Optional path to compiled sums.cpp')
    ap.add_argument('--fields',help='Optional path to compiled fields.cpp')
    ap.add_argument('--build',action='store_true',help='Regenerate CSV files, both executables are required.')
    args=ap.parse_args()
    quadrature()
    trial=lines(base/'trials.txt')
    sums=run(args.sums,trial) if args.sums else lines(base/'sums.txt')
    inp=[t+' %d %d'%endpoint(0,x.split()) for t,x in zip(trial,sums)]
    if args.fields:
        raw=run(args.fields,inp)
        heads=raw[::N+1]
        two=[r.rsplit(',',1) for i,r in enumerate(raw) if i%(N+1)]
        vals=[r[0] for r in two]
        upper=['t,i,Dhi']+[','.join([*r[0].split(',')[:2],r[1]]) for r in two]
    else:
        heads=lines(base/'heads.csv')
        fields=lines(base/'fields.csv')
        need(fields[0]==columns,'column names')
        vals=fields[1:]
        upper=lines(base/'upper.csv')
    need(len(upper)==46*N+1 and upper[0]=='t,i,Dhi','D upper')
    for i,(r,t) in enumerate(zip(vals,upper[1:])):
        v=t.split(',')
        need(v[:2]==r.split(',')[:2] and int(v[2])>=int(r.split(',')[10]),'density enclosure')
    need(len(heads)==len(sums)==len(trial)==46 and len(vals)==46*N,'count')
    new=[]
    for j,(t,x,y) in enumerate(zip(trial,sums,heads)):
        out=convert(t,x,y,vals[j*N:(j+1)*N])
        need(out[0]==j+54,'order')
        new.append(out)
    def store(name,rows):
        path=base/name
        if args.build:
            need(args.fields and args.sums,'regeneration')
            path.write_text('\n'.join(rows)+'\n',encoding='ascii')
        else: need(lines(path)==rows,('saved rows',name))
    store('summary.csv',[titles]+[','.join(map(str,v)) for v in new])
    store('heads.csv',heads);store('fields.csv',[columns]+vals);store('upper.csv',upper);store('sums.txt',sums)
    print('PASS references',len(new),'cells',len(vals),'minimum H floor',min(v[6] for v in new),
          'max residuals',max(v[14] for v in new),max(v[15] for v in new),'minimum origin integral floor',min(v[22] for v in new),'unit 1e-6')
    print('quadrature:', 'recalculated' if args.sums else 'saved', 'field arrays:', 'recalculated' if args.fields else 'saved')
if __name__=='__main__':
    main()
