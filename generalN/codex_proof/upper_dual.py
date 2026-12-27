"""Exact rational upper bounds for beta=1, n>=24, 3/10<=a<=9/10.
NumPy computes trial multipliers only. All checks use python-flint rationals.
Run without -O. See commutator_dual.md for derivation.
"""

import os,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.codex_math_dependencies'))
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
# Floating-point guesses
def basis(m):
    i,j=np.triu_indices(m,1)
    T=np.zeros((len(i),m,m))
    T[np.arange(len(i)),i,j]=1
    T[np.arange(len(i)),j,i]=-1
    return T
def makeM(q):
    i=np.arange(1,q+1)
    M=np.diag(1/i+1/(i+1))+np.diag(1/i[1:],1)+np.diag(1/i[1:],-1); M[-1,-1]-=1/(q+1)
    c0=1/i+1/(i+1)
    return M,c0
def Rmat(m,a,n,T,S,R):
    d=np.arange(m)
    C=1/(abs(d[:,None]-d[None,:])+np.eye(m))-np.eye(m)-a*np.diag(d)
    F=C@T-T@C+S
    r=np.arange(m,R+1)
    V=np.concatenate([F, (2/(r[:,None]-d[None,:]))@T],axis=-2)
    return F,np.diff(V*(1-np.arange(R+1)[:,None]/n),axis=-2)
def solve(m,a,n):
    R=min(int(n)-1,80)
    E=basis(m)
    T=np.concatenate([E,np.zeros_like(E)])
    S=np.concatenate([np.zeros_like(E),E])
    F,V=Rmat(m,a,n,T,S,R)
    r=np.arange(1,R+1)
    M,c=makeM(22)
    red=M@np.linalg.solve(M+a*np.eye(22),c)
    b=2/r+1/(n-r)+1/(n-r+1); b[0]-=a/2+2/n
    for j in range(1,23):
        if n-j<=R: b[n-j-1]-=red[j-1]
    # Negative sum of squared row sums gives a dual norm by alternating sums.
    for j in reversed(range(R-1)):
        V[:,j,1:]-=V[:,j+1,1:]
    for s in range(1,m):
        a1=V[:,0,s]*(1-s/n)
        V[:,s-1,0]-=a1
        V[:,s,0]+=a1
    V[:,0,1:]=0
    b[0]*=(4/3)**.5; V[:,0,0]*=(4/3)**.5
    g=V[:,:,0]@b+2*a*F[:,0,0]
    V[:,:,1:]*=2
    V=V.reshape(V.shape[0],-1)
    H=V@V.T
    y=-np.linalg.solve(H+np.eye(len(H))*1e-8,g)
    return np.tensordot(y,T,axes=1),np.tensordot(y,S,axes=1)

# Exact verification
from flint import fmpq as Q, fmpq_mat as Mat
if not __debug__:
    raise RuntimeError("Run without -O")
m=16
R=224
q=22
D=10**8
def toQ(x):
    return Q(int(round(x*D)),D)
def qmat(A):
    return Mat([[toQ(x) for x in row] for row in A])
def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))
def skew(A):
    return A==-A.transpose()
def h(k):
    return sum(Q(1,i) for i in range(1,k+1))
M=Mat(q,q)
for i in range(1,q+1):
    for j in (i-1,i-2):
        for k in (i-1,i-2):
            if j>=0 and k>=0:
                M[j,k]+=Q(1,i)
I=Mat(np.eye(q,dtype=int).tolist())
c0=[Q(1,i)+Q(1,i+1) for i in range(1,q+1)]
C=Mat([[Q(1,abs(i-j)) if i!=j else 0 for j in range(m)] for i in range(m)])
E=Mat([[Q(2,i-j) for j in range(m)] for i in range(m,R+1)])
# Data for all finite n blocks
def bc(n):
    c=[Q(0)]+[Q(2,r)+Q(1,n-r)+Q(1,n-r+1) for r in range(1,n)]
    c[1]-=Q(2,n)
    return c,dot(c,c)
fn={n:bc(n) for n in range(24,R+2)}
z2up=sum(Q(1,i*i) for i in range(1,201))+Q(1,200)
L=R+2
c2up=6*z2up+1+Q(1,L**2)+8*h(L-1)/L+8*h(L)/(L+1)
assert c2up<13
def coefficients(a,T,A):
    assert skew(T) and skew(A)
    K=Mat(C)
    for j in range(m):
        K[j,j]=-a*j
    F=K*T-T*K+A
    W=Mat(R+1,m,F.entries()+(E*T).entries())
    V=Mat([[W[r,j]-W[r-1,j] for j in range(m)] for r in range(1,R+1)])
    X=Mat([[(r-1)*W[r-1,j]-r*W[r,j] for j in range(m)] for r in range(1,R+1)])
    # cost of nonfirst columns via V_r=P_r+P_{r+1}
    for r in reversed(range(R)):
        for j in range(1,m):
            V[r,j]=2*V[r,j]-(V[r+1,j] if r<R-1 else 0)
            X[r,j]=2*X[r,j]-(X[r+1,j] if r<R-1 else 0)
    # Z[1,s]=-(1-s/n)(Z[s,0]-Z[s+1,0]). Feed Pi[1,s] into column 0.
    Quad=[Q(0)]*R
    for j in range(1,m):
        u,v=V[0,j]/2,X[0,j]/2
        for k,sgn in [(j-1,-1),(j,1)]:
            V[k,0]+=sgn*u
            X[k,0]+=sgn*(v-j*u)
            Quad[k]-=sgn*j*v
        V[0,j]=X[0,j]=Q(0)
    alpha=beta=gamma=Q(0)
    rows=[None]
    for r in range(1,R+1):
        v=[V[r-1,j] for j in range(m)]
        x=[X[r-1,j] for j in range(m)]
        if r==1:
            alpha+=v[0]**2/3
            beta+=2*v[0]*x[0]/3
            gamma+=x[0]**2/3
        alpha+=dot(v,v)
        beta+=2*dot(x,v)
        gamma+=dot(x,x)
        # For finite n=r+1, the last form contains Z_n + Z_(n-1).
        # Keep the extra cost 4*sum_s Pi[n,s]^2, even though Z_n=0.
        extra=Q(0)
        if r<R:
            extra=sum((V[r,j]+X[r,j]/(r+1))**2 for j in range(1,m))
        rows.append((v[0],x[0],extra,Quad[r-1],alpha,beta,gamma))
    tail=Q(4,3*(R-m)**3)*sum(sum(abs(T[k,j]) for k in range(m))**2 for j in range(m))
    # 4 ||alternating sums of ignored tail||^2 <= ztail
    ztail=4*tail*(1+Q(3*R,R-m))
    return 4*a*F[0,0],rows,tail,ztail+16*tail/(R-m)
def bound(a,T,A,nstart,nstop,hi):
    y=(M+hi*I).inv()*Mat([[u] for u in c0])
    red=(M*y).entries()
    assert min(red)>=0 and all(x<=y for x,y in zip(red,c0))
    saved=dot(red,c0)
    const,rows,tail,ztail=coefficients(a,T,A)
    out=[]
    for n in range(nstart,L if nstop is None else nstop+1):
        c,c2=fn[n]
        b=c.copy()
        b[1]-=a/2
        base=c2-c[1]**2+4*b[1]**2/3-saved
        b[1]*=Q(4,3)
        for j in range(1,q+1):
            b[n-j]-=red[j-1]
            base-=2*red[j-1]*(c[n-j]-c0[j-1])
        *_,alpha,beta,gamma=rows[n-1]
        cross=sum(b[r]*(rows[r][0]+rows[r][1]/n) for r in range(1,n))
        fix=sum((Q(4,3) if r==1 else 1)*rows[r][3]/n**2*
                (2*(rows[r][0]+rows[r][1]/n)+rows[r][3]/n**2)
                +2*b[r]*rows[r][3]/n**2 for r in range(1,m+1))
        val=base+const+alpha+beta/n+gamma/n**2+2*cross+rows[n-1][2]+fix
        out.append((val,n))
    if nstop is None:
        # Bound all larger n simultaneously
        base=c2up-4+(4-a+Q(2,L*(L-1)))**2/3-saved
        *_,alpha,beta,gamma=rows[R]
        for t in [Q(0),Q(1,L)]:
          for z in [Q(0),Q(1,L*L)]:
            cross=fix=Q(0)
            for r in range(1,R+1):
                v=rows[r][0]+t*rows[r][1]
                f=z*rows[r][3]
                fix+=(Q(4,3) if r==1 else 1)*f*(2*v+f)
                v+=f
                if r==1:
                    cross+=(2-a/2)*Q(4,3)*v+Q(4,3*L*(L-1))*max(0,v)
                else:
                    cross+=Q(2,r)*v+Q(2,L-r)*max(0,v)
            val=const+(1+Q(1,100))*(base+alpha+beta*t+gamma*t*t+fix+2*cross)+101*(tail+ztail)
            out.append((val,L))
    return max(out)

def test(lo,hi):
    out=[]
    for start,stop,nom in [(24,63,30),(64,127,80),(128,None,500)]:
        T,A=solve(m,float((hi+lo)/2),nom)
        T,A=qmat(T),qmat(A)
        v,n=max(bound(a,T,A,start,stop,hi) for a in (lo,hi))
        out.append((v,n))
    return out

limits=(Q(58,10),Q(455,100),Q(386,100))
previous=30
record=[Q(0)]*3
for i,j in [(k,k+2) for k in range(30,90,2)]:
    assert i==previous
    previous=j
    out=test(Q(i,100),Q(j,100))
    for b,(v,n) in enumerate(out):
        assert v < limits[b], (b,i,j,n,v)
        record[b]=max(record[b],v)
    print(f"[{i}/100,{j}/100]",[(round(float(v),8),n) for v,n in out],flush=True)
assert previous==90
print("PASS - maxima for n=24..63,64..127,128..infinity:",[round(float(v),8) for v in record])
