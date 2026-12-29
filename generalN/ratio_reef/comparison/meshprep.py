"""Prepare outward interval values for each cell of the residual calculation."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'ratio_crest'/'sensitivity'))
import mesh
from mesh import R
def bounds(x):
    l=int((x*2**38).lower().floor().unique_fmpz())
    h=int((x*2**38).upper().ceil().unique_fmpz())
    if not -2**53<l<=h<2**53: raise ValueError(x)
    return l,h
def row(*xs):print(*(i for x in xs for i in bounds(x)))
N=int(sys.argv[1])
if N<1024 or N>8192 or N&(N-1):raise ValueError(N)
v,l,_,_=mesh.boxes(N)
av,al,*_=mesh.singular(N,v,l)
c=mesh.true_C; b=mesh.true_b; u=mesh.true_u
A=mesh.true_A/c**2;I=mesh.true_I/c**3
print(N)
row(u,b,1/c,A,I,I/A,mesh.V1-mesh.MV)
row(1/mesh.A,2*mesh.J0/(mesh.A*c),-2*mesh.I0/(mesh.A**2*c))
row(*(N*mesh.moment(k*mesh.b,R(1)/N) for k in range(1,5)))
def end(t):
    return (N*mesh.moment(t,R(1)/N))
row(av-mesh.MV,al/c,((al-l[0])/2+l[-1])/c,end(b)/c,end(2*b)/c**2)
for j in range(N):
    x=R(j)/N
    f=(x**(-b)/c).max(R(1)) if j else R(0)
    g=((R(1)/N)**(1-b)/c if not j else x*f)
    if j==0:g=R(0)
    w=(u-x).max(R(0))**(2-b) if x<u else R(0)
    row(v[j]-mesh.MV,l[j]/c,f,g,w)
for x in (R(N+0)/N,R(N+1)/N,R(N+2)/N):
    row(R(0),R(0),R(1),x,R(0))
