"""Replay the tail-coefficient comparisons using the b=.229 capped certificates."""
from fractions import Fraction as Q
from pathlib import Path
import sys, csv, gzip
from functools import lru_cache
import numpy as np
cap=Path(__file__).resolve().parents[2]/"ratio_tide"/"cap"
sys.path.insert(0,str(cap))
import verify as V
from verify import ceil,need,refine as R,T,L,S,Z
M=Q(8857,10000)
@lru_cache(None)
def factors(u):
    # xi^(-s)>560 ; x^(.084/.458) from above.
    j=Q(u,1000)*560
    d=Q(V.root(j,Q(1,2),10**6),10**6)
    return Q(84,313)/d,Q(84,542)/j,Q(102,1000)*(V.root(Q(u,1000),Q(42,229),10**6)+1)/10**6

def check(lo,hi,w):
    t=hi[0]
    F=V.F
    amp=np.maximum(F,np.maximum.reduce([V.ampf(i,v)[0] for i,v in zip([1,544,256],lo)]))
    A=int(np.maximum(S,amp**2*(S*9999)//(10000*F**2)).sum())//L
    cref=next(c for y,c in V.schedule if y>=hi[1])
    c,fit=V.select(lo,hi,A,cref)
    if fit:
        old=np.maximum(S,amp**2*(S*9999)//(10000*F**2))
        penalty=V.extra.cap(hi,w,old,V.lofac)
        if c+penalty<cref:cref=c+max(penalty,1)
    c,fit=V.select(lo,hi,A,cref)
    amp=np.maximum(amp,V.ampf(w*32,lo[3])[0])
    low0=int(amp[0]**2*(S*9999)//(10000*F**2))
    par=R.coeff(lo[0],hi[1],amp,c,fit,low0,0,0,hi,w,V.lofac)
    m3,m2,loss=factors(t)
    # Relative loss for the old cap. In the plain case m <= 12.
    ep=Q(c*S,1000*A)
    bound=loss*ep/(ep-12*m2)
    if not par:return bound
    kap,K,B,zeta,eta=par
    e=ep-Q(zeta,T)
    f=Q(kap,T)
    factor=e-f*m3-12*m2
    need(factor>0,"positive deficit")
    bound=max(bound,e*loss/factor)
    if lo[0]<600:return bound
    # Identical integer quantities to the finer() branch in ratio_tide/cap.
    mass,mom,_,_=R.caps(hi,w,V.lofac)
    m=max(500,hi[2])
    clow=c*1000-(91*(hi[1]-lo[0]) if fit else 0)
    W=V.tdmin*(970*t)//T
    ids=V.tdmin<=R.prvals[0]
    W[ids]=np.maximum(W[ids],V.tdmin[ids]*lo[0]//Z)
    r=np.maximum(0,(clow*W-(int(mom*T)-V.tdmoment)*(R.sqroot(T*W)+1))//T)
    den=int(mass*T)+ceil(V.tdcap*m,Z)-V.tdshift
    gs=(r*T//den)*T//den
    X=ceil(m*V.tdmax,Z)
    z=np.maximum(0,T-ceil(X,2000))
    p=(2*T-z)*z//T
    q=ceil(2*X*(2000*T-X),2000*T)
    need(gs.max()<400*T and q.min()>=0 and q.max()<=1000*T,"bands")
    zz=int((gs*p//T)@V.tdweight)//(2**26)
    et=ceil(int(ceil(gs*q,T)@V.tdweight),2**26)
    ea=ep-Q(zz,T)
    need(ea>0,"positive leading coefficient")
    change=e-ea+max(0,Q(eta-et,T))*m2
    return max(bound,(change+loss*ea)/factor)
def run():
    need(Q(2**20)**229>560**500,"power")
    need((2*Q(458,1000)/Q('.102'))**(229*250)*Q(1,10**8)**(42*250)<Q(1,2**20)**(21*229),"cap")
    V.prepare()
    peak=Q(0);count=0
    for i in range(21):
        with gzip.open(cap/"weights"/("witness_%02d.csv.gz"%i),"rt",encoding="ascii") as fp:
            for row in csv.reader(fp):
                if row[9]=="empty" or int(row[4])<=540:continue
                lo,hi=list(map(int,row[:4])),list(map(int,row[4:8]))
                value=check(lo,hi,int(row[8]) or 17)
                if value>peak:peak=value;worst=lo,hi
                count+=1
        print(i,count,float(peak),worst,flush=True)
    print("max deficit",peak)
    need(peak<1-M,"moment")
    print("PASS",count,"normalized moment <=",M)
if __name__=="__main__":run()
