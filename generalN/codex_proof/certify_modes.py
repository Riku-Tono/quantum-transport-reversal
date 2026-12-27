"""Exact interval proof of B(-a)>B(a) for n=N-1>=24 and 9/10<=a<=2.
Uses numpy solely to guess approximate eigenvectors. All inclusions, signs and
coefficient bounds use rational arithmetic via python-flint. Run without -O.
"""
import os,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.codex_math_dependencies'))
os.environ["OPENBLAS_NUM_THREADS"]="1"
from flint import fmpq as Q, fmpq_mat as Mat
import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O")
m=23
I=range(1,m+1)
T=10**12
def up(x):
    return Q((x*T).ceil(),T)
def down(x):
    return -up(-x)
def col(v):
    return Mat([[x] for x in v])
def absM(A):
    return Mat(A.nrows(),A.ncols(),list(map(abs,A.entries())))
def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))
def h(k,r=1):
    return sum((Q(1,j**r) for j in range(1,k+1)),Q(0))

# Integral bounds for zeta(2), zeta(3)
Z=8192
z2lo=down(h(Z,2)+Q(1,Z+1))
z2hi=up(h(Z,2)+Q(1,Z))
z3hi=up(h(Z,3)+Q(1,2*Z*Z))
# Full row sum in the tail block, see Eq. (11)
tail=Q(203,1000)
for i in range(m+1,200):
    rowsum=3*h(i-1)/i+2*h(i-1,2)+Q(2,i*i)-z2lo
    assert rowsum-sum(Q(i,j*j*(i-j)) for j in I)<tail
assert 3*h(199)/200 + z2hi + Q(2,200**2)-h(m,2)<tail
# Bounds on tail forcing of head equations
Gamma=col([up((h(m)-h(m-i))/i**2 - (z2lo-h(m,2))/i) for i in I]+[up(z3hi-h(m,3))])
t=[Q(1,i) for i in I]
i_np=np.arange(1.,m+1)
C=np.zeros((m+1,m+1))
for i in range(m+1):
    for j in range(i):
        C[i,j]=C[j,i]=1/(i-j)

def enclose(a,w,k):
    # a=center, w=halfwidth.  z_i=-v_{i+1}/v_1 for i<=m, delta=a-lambda.
    v=np.linalg.eigh(C+np.diag(float(a)*np.arange(m+1)))[1][:,k]
    z=[Q(int(round(u*T)),T) for u in -v[1:]/v[0]]
    d=down(dot(t,z))
    A=Mat([[a*i+d if i==j else Q(1,abs(i-j)) for j in I] for i in I])
    J=Mat([[A[i,j] for j in range(m)]+[z[i]] for i in range(m)]+[[-x for x in t]+[1]])
    B=J.inv()
    r0=absM(B*col((A*col(z)-col(t)).entries()+[d-dot(t,z)]))
    r1=absM(B*col([i*z[i-1] for i in I]+[0]))*w
    r2=absM(B)*Gamma
    absB=absM(B)
    # Test simultaneous inclusion of head and tail boxes under a continuous map.
    def transform(R,l,u):
        nonlinear=absB*col([(w*i+R[m])*R[i-1] for i in I]+[0])
        newR=[up(x) for x in (r0+r1+r2*max(abs(l),abs(u))+nonlinear).entries()]
        tl=sum(min(x,x*Q(m+1,m+1-i)) for i,x in enumerate([z[j]-R[j] for j in range(m)],1))
        tu=sum(max(x,x*Q(m+1,m+1-i)) for i,x in enumerate([z[j]+R[j] for j in range(m)],1))
        denlo=a-w+min(Q(0),d-R[m])/(m+1)
        denhi=a+w+max(Q(0),d+R[m])/(m+1)
        assert denlo>0
        L=1-tu-tail*max(0,u)
        U=1-tl-tail*min(0,l)
        return newR,down(min(L/denlo,L/denhi)),up(max(U/denlo,U/denhi))
    R=[Q(0)]*(m+1)
    l,u=Q(0),Q(1)
    for _ in range(40):
        r,x,y=transform(R,l,u)
        if all(x1<=y1 for x1,y1 in zip(r,R)) and x>=l and y<=u:
            return [z[i]-R[i] for i in range(m)],[z[i]+R[i] for i in range(m)],l,u,d-R[m],d+R[m]
        R=[q+Q(1,T) for q in r]
        l=x-Q(1,T); u=y+Q(1,T)
    raise ArithmeticError("box not invariant",float(a),float(w),k)

# H_i bounds; no transcendental evaluation.
H=[Q(0)]
for j in range(1,Z+1):
    H.append(down(H[-1]+Q(1,j)))
def Hlo(j):
    return H[j]
def Hhi(j):
    return H[j]+Q(j,T)

def nblocks():
    L=m+1
    while True:
        U=(L if L<100 else min(L*11//10,Z-1)) if L<Z else None
        rl=[Q(L,L-i) for i in I]
        ru=[Q(U,U-i) if U else Q(1) for i in I]
        # theta=sum_{i>m} n/((n-i)*i^2)
        theta0=z2lo-Q(1,L-1)-h(m,2)
        theta1=z2hi-h(m,2)
        if U:
            theta0+=(Hlo(L-1)-Hhi(m)+Hlo(L-m-1))/U
            theta1+=(Hhi(U-1)-Hlo(m)+Hhi(U-m-1))/L
        else:
            theta1+=2*Hhi(L-1)/L
        theta0=max(Q(0),theta0)
        assert theta0<=theta1
        # Explicit ||c||^2 bound from Eq. (6)
        c2=6*z2hi+1+Q(1,L*L)+8*Hhi(L-1)/L+8*Hhi(L)/(L+1)
        if U:
            c2-=Q(14,U)
        yield L,U,rl,ru,theta0,theta1,c2
        if U is None:
            break
        L=U+1

blocks=list(nblocks())
# Truncated quadratic form retained in the upper estimate for B(a)
r0=m-1  # Keep the final coordinate l=n-1 separate even for n=24.
M=Mat(r0,r0)
for i in range(1,r0+1):
    for r in [i-1,i-2]:
        for s in [i-1,i-2]:
            if r>=0 and s>=0:
                M[r,s]+=Q(1,i)
Id=Mat(np.eye(r0,dtype=int).tolist())
c0=col([Q(1,i)+Q(1,i+1) for i in range(1,r0+1)])

def test(lo,hi,modes=4):
    a,w=(lo+hi)/2,(hi-lo)/2
    boxes=[enclose(a,w,k) for k in range(modes)]
    for k in range(modes-1):
        assert boxes[k][-2]>boxes[k+1][-1]
    red=M*(M+Id*hi).inv()*c0
    assert min(red.entries())>=0
    saved=down(dot(c0.entries(),red.entries()))
    lower=[]
    for L,U,rl,ru,tl,tu,c2 in blocks:
        rhs=c2-4+(4-lo+Q(2,L*(L-1)))**2/3-saved
        val=Q(0)
        for zl,zu,l,u,dl,du in boxes:
            Wlo=sum(min(x*y,x*z) for x,y,z in zip(zl,rl,ru))+min(l*tl,l*tu)
            Whi=sum(max(x*y,x*z) for x,y,z in zip(zu,rl,ru))+max(u*tl,u*tu)
            assert Wlo<=Whi
            val+=down(1/max(1-Wlo,Whi-1)**2)
        assert val>1
        lower.append((lo**2*(val-1)-rhs,L))
    return min(lower)

parts=[(90,95,1,4),(95,105,2,4),(105,120,3,4),(120,150,5,2),(150,200,10,2)]
previous=90
minimum=100
count=0
for start,stop,step,modes in parts:
    for i in range(start,stop,step):
        assert i==previous
        previous=i+step
        v,L=test(Q(i,100),Q(previous,100),modes)
        print(f"a in [{i}/100, {previous}/100], modes={modes}, min bound={float(v):.8f} at n-block starting at {L}",flush=True)
        assert v>Q(1,50)
        minimum=min(minimum,v)
        count+=1
assert previous==200
print(f"PASS: {count} a intervals x {len(blocks)} n blocks, scaled margin >1/50; min={float(minimum):.8f}")
