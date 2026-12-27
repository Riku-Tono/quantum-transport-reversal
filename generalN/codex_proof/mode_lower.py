"""Exact head-tail enclosure proving a lower bound on B(-a).
All tolerances for the final tests are integers or rational. NumPy proposes
centers, slope predictors, preconditioners and box sizes only.
"""
import os,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.codex_math_dependencies'))
os.environ["OPENBLAS_NUM_THREADS"]="1"
from math import lcm
import numpy as np
from flint import fmpz_mat as ZM, fmpq as Q

if not __debug__: raise RuntimeError('Do not use -O')
T=10**12
D=lcm(T,*range(1,64))
tail=Q(98,1000)

def H(n,j=1):
    return sum((Q(1,i**j) for i in range(1,n+1)),Q(0))

# Upper bounds for head forcing from the tail and the tail block.
h2=H(1024,2)
zeta_lo=h2+Q(1,1025)
zeta_hi=h2+Q(1,1024)
m=63
for i in range(64,300):
    s=3*H(i-1)/i+2*H(i-1,2)+Q(2,i*i)-zeta_lo
    assert s-sum(Q(i,j*j*(i-j)) for j in range(1,m+1)) < tail
assert 3*H(299)/300 + zeta_hi + Q(2,300**2)-H(m,2) < tail
def up(x):
    return Q((x*T).ceil(),T)
G=[up(H(1024,3)+Q(1,2*1024**2)-H(m,3))]
G += [up((H(m)-H(m-i))/i**2-(zeta_lo-H(m,2))/i) for i in range(1,m+1)]

def moments(z):
    # Bounds on 1 - sum_j z_j/(1-j/i), i>=64.
    p=[sum(x*(j**k) for j,x in enumerate(z,1)) for k in range(6)]
    rem=[x*Q(j**6,64**5*(64-j)) for j,x in enumerate(z,1)]
    parts=[p[k]/64**k for k in range(1,6)]+rem
    return (1-p[0]-sum(max(0,t) for t in parts),
            1-p[0]-sum(min(0,t) for t in parts))

def roundint(A):
    return np.rint(A*T).astype(np.int64).tolist()

def box(n,a,w,k):
    # For n<64 the full finite problem is used. n=64 handles all n>=64.
    m=n-1
    i=np.arange(n,dtype=float)
    C=1/(abs(i[:,None]-i)+np.eye(n))-np.eye(n)
    v=np.linalg.eigh(C+np.diag(float(a)*i))[1][:,k]
    z=-v[1:]/v[0]
    x0=np.r_[z@C[0,1:],z]
    J0=C.copy()
    J0[0,:]=-C[0,:]; J0[0,0]=1
    J0[1:,0]=z
    J0[1:,1:]+=np.diag(float(a)*i[1:]+x0[0])
    B0=np.linalg.inv(J0)
    x1=-B0@(i*x0)
    b=roundint(B0)
    B=ZM(b)
    X=roundint(x0)
    Y=roundint(x1)
    x=[Q(t,T) for t in X]
    y=[Q(t,T) for t in Y]
    # Exact Jacobian J/D at the rounded center. D is divisible by T and 1..63.
    J=[[D]+[-D//j for j in range(1,n)]]
    for j in range(1,n):
        J.append([X[j]*(D//T)]+[D//abs(j-l) if j!=l else
                   int(a*D)*j+X[0]*(D//T) for l in range(1,n)])
    J=ZM(J)
    I=ZM(n,n)
    for j in range(n):I[j,j]=1
    E=B*J-I*(T*D)
    assert max(abs(v) for v in E.entries())*n*10**7 <= T*D
    # Check F(x0) and J x1 + dF/da directly.
    Q0=(J*ZM([[t] for t in X])).entries()
    Q1=(J*ZM([[t] for t in Y])).entries()
    for j in range(n):
        v=Q0[j] - (X[j]*X[0]*(D//T)+D*T//j if j else 0)
        assert abs(v)*10**9 <= T*D
        assert abs(Q1[j]+D*j*X[j])*10**9 <= T*D
    # Numerical proposal of radii with strict slack.
    geom=n==64
    g=np.array(list(map(float,G))) if geom else np.zeros(n)
    a0,wd=float(a),float(w)
    lo,hi=moments(x[1:]) if geom else (Q(0),Q(0))
    tiny=2e-9
    r=np.zeros(n)
    l,u=0.,0.
    for _ in range(180):
        p=r+wd*abs(x1)
        nonlinear=(wd*i+p[0])*p
        nonlinear[0]=0.
        new=abs(B0)@(g*max(abs(l),abs(u))+nonlinear+tiny)+2e-7*r.max()+tiny
        if geom:
            err=sum(p[1:]*(64/(64-i[1:])))
            d0=a0-wd+min(0,x0[0]-p[0])/64
            d1=a0+wd+max(0,x0[0]+p[0])/64
            v0=float(lo)-err-.098*max(0,u)
            v1=float(hi)+err-.098*min(0,l)
            assert d0>0
            l1=min(v0/d0,v0/d1)-1e-6
            u1=max(v1/d0,v1/d1)+1e-6
        else:
            l1=u1=0.
        assert new.max()<5
        if (new<=r).all() and l1>=l and u1<=u: break
        r=new*1.00002+tiny
        l=l1-1e-6; u=u1+1e-6
    else:
        raise ValueError('box did not close')
    # Exact self-inclusion check for the rounded candidate.
    r=[Q(t,T) for t in roundint(r)]
    l,u=Q(int(round(l*T)),T),Q(int(round(u*T)),T)
    assert l<=u and min(r)>=0
    p=[v+w*abs(t) for v,t in zip(r,y)]
    if geom:
        err=sum(p[j]*Q(64,64-j) for j in range(1,n))
        d0=a-w+min(Q(0),x[0]-p[0])/64
        d1=a+w+max(Q(0),x[0]+p[0])/64
        assert d0>0
        assert lo-err-tail*max(0,u)>=max(d0*l,d1*l)
        assert hi+err-tail*min(0,l)<=min(d0*u,d1*u)
    gamma=G if geom else [Q(0)]*n
    eps=Q(1,10**9)*(1+w)
    forcing=[eps+max(abs(l),abs(u))*gamma[j]+((w*j+p[0])*p[j] if j else 0) for j in range(n)]
    prod=ZM(n,n,list(map(abs,B.entries())))*ZM([[(t*T).ceil()] for t in forcing])
    assert all(Q(s,T*T)+max(r)*Q(1,10**7)<=v for s,v in zip(prod.entries(),r))
    return x[1:],y[1:],r[1:],l,u,x[0]-p[0],x[0]+p[0]

def test(n,start,stop,modes):
    a,w=Q(start+stop,2000),Q(stop-start,2000)
    assert int(D*a)==D*a
    boxes=[box(n,a,w,j) for j in range(modes)]
    for j in range(modes-1):assert boxes[j][-2]>boxes[j+1][-1]
    def val(L,U=None):
        s=Q(0)
        for x,y,r,l,u,_,_ in boxes:
            # Expand sum x_j/(1-j/N) through degree five.
            if L==U:
                weights=[Q(L,L-j) for j in range(1,n)]
                cen=sum(t*v for t,v in zip(weights,x))
                dx=w*abs(sum(t*v for t,v in zip(weights,y)))
                rad=sum(t*v for t,v in zip(weights,r))+dx
                dlo=dhi=cen
            else:
                assert L>=128 and U is None
                dlo,dhi=(1-t for t in moments_generic(x,L)[::-1])
                rad=w*max(abs(1-t) for t in moments_generic(y,L))
                rad+=sum(v*Q(L,L-j) for j,v in enumerate(r,1))
            if n==64:
                if L==U:
                    theta=sum(Q(L,j*j*(L-j)) for j in range(64,L))
                    dlo+=min(theta*l,theta*u); dhi+=max(theta*l,theta*u)
                else:
                    tl=zeta_lo-Q(1,L-1)-H(63,2)
                    th=zeta_hi-H(63,2)+2*H(L-1)/L
                    dlo+=min(tl*l,th*l); dhi+=max(tl*u,th*u)
            s+=1/max(1-dlo+rad,dhi-1+rad)**2
        return (a-w)**2*(s-1)
    if n<64:return [val(n,n)]
    return [min(val(L,L) for L in range(64,128)),val(128)]

def moments_generic(z,L):
    p=[sum(x*(j**k) for j,x in enumerate(z,1)) for k in range(6)]
    rem=[x*Q(j**6,L**5*(L-j)) for j,x in enumerate(z,1)]
    parts=[p[k]/L**k for k in range(1,6)]+rem
    return (1-p[0]-sum(max(0,t) for t in parts),
            1-p[0]-sum(min(0,t) for t in parts))

if __name__=='__main__':
    totals=[Q(100)]*3
    for n in range(24,65):
        pieces=[(300,400,20),(400,600,40),(600,900,50)] if n<64 else [
          (300,340,8),(340,400,15),(400,500,25),(500,900,50)]
        prev=300
        for s,e,w in pieces:
            for start in range(s,e,w):
                assert start==prev
                prev=start+w
                cert=test(n,start,prev,4)
                if n<64:
                    assert cert[0]>Q(58,10),(n,start,float(cert[0]))
                    totals[0]=min(totals[0],cert[0])
                else:
                    assert cert[0]>Q(455,100) and cert[1]>Q(386,100),(n,start,*map(float,cert))
                    totals[1]=min(totals[1],cert[0])
                    totals[2]=min(totals[2],cert[1])
        assert prev==900
        print('head size',n,'running bounds',*[float(v) for v in totals],flush=True)
    print('PASS: scaled lower > 5.8 (24-63), >4.55 (64-127), >3.86 (128-infinity).')

