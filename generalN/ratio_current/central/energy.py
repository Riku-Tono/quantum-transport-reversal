"""Row-independent upper bound for the quadratic form, including nonmonotone arguments."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from math import isqrt

def need(ok):
    if not ok:
        raise ArithmeticError("energy certificate")

n=256
scale=10**7
def floorpow(i,p):
    if not i:return 0
    v=int((i/n)**(p/1000)*scale)
    x=scale**1000*i**p
    y=n**p
    while v**1000*y>x:v-=1
    while (v+1)**1000*y<=x:v+=1
    return v
a=[floorpow(i,770) for i in range(n+1)]
def certify(t,gamma):
    # Lower f(j) <= F(j/n). Exact floor of sqrt(t/1000-0.000002) times a lower power.
    t0=t*1000-2
    f=[0]
    for j in range(1,n+1):
        v=max(scale,int(scale*(t0/10**6)**.5*(j/n)**(-.229)))
        y=(t0*scale**2//10**6)**500*n**229
        while v>scale and v**1000*j**229>y:v-=1
        f.append(v)
    data=[]
    for i in range(n):
        row=[]
        for j in range(n):
            v=f[abs(i-j)+1]
            if i+j>=n:
                k=gamma*v*v//(100*scale)+(i+j-n)*scale//n
            else:
                gu=(((a[n-i]+1)*(a[n-j]+1)-a[i]*a[j])*1000+770*scale-1)//(770*scale)
                if 2*gamma*v>=100*gu:
                    k=(gamma*v*v-100*gu*v)//(100*scale)
                else:k=(-100*gu*gu)//(4*gamma*scale)
            row.append(k)
        data.append(row)
    k=np.array(data,dtype=np.int64)
    need(np.max(abs(k))<100*scale and np.array_equal(k,k.T))
    d=k.sum(axis=1)
    need(min(d)>0)
    # M = diag(d) - K + 1 1^T * scale, normalized by n*scale.
    M=np.diag(d)-k+scale
    need(np.max(abs(M))<5*n*scale)
    S=256*10**5
    proposal=np.rint(S*np.linalg.cholesky(M/(n*scale)-.0001*np.eye(n)))
    need(np.all(np.isfinite(proposal)) and np.all(abs(proposal)<2*S))
    L=proposal.astype(np.int64)
    need(np.max(abs(L))<2*S and n*(2*S)**2<2**63)
    need(S*S%(n*scale)==0)
    E=M*(S*S//(n*scale))-L@L.T
    need(np.max(abs(E))<10**11)
    margin=2*E.diagonal()-abs(E).sum(axis=1)
    need(min(margin)>0)
    print("PASS t >=",t0,"/10^6  gamma =",gamma,"/100  min row",min(d)," Cholesky margin",min(margin))
if __name__=="__main__":
    for t,gamma in [(540,72),(610,71),(660,69),(760,67),(830,65),(900,63),(940,62)]:certify(t,gamma)
