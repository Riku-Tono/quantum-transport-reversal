"""Interval values of the trial functions on dyadic cells. Python + python-flint."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"ratio_surf"/"upper"))
from quad import Q,R,ctx,coefs,adjcoefs,adjoint,J0,I0,u,l,h,b,s,a,q,C,C2,A,width,point
ctx.prec=140
def need(check,msg):
    if not check: raise ArithmeticError(msg)
def rb(x,y):
    return R(x).union(R(y))
true_b=rb("0.22963485289499073","0.22963485289499074")
true_u=rb("0.666197291657","0.666197291856")
true_C=true_u**(-true_b)
true_A=true_C**2*(true_u/(1-2*true_b)+1-true_u)
true_I=rb("1.0989513","1.0989514")
powers=[a,2*a-1,3*a-1,4*a-1,q,1-3*b,2-5*b]
def integral(coeff,p):
    ans=R(0)
    for i in range(len(coeff)):
        ans+=coeff[i]/(p+i+1)
    return ans
def moment(p,x):
    return x**(1-p)/(1-p)
def calcmeans():
    v=moment(s,l)/A
    lam=3*J0*moment(b,l)/A-3*I0*moment(s,l)/A**2
    for i,w in enumerate(width):
        v+=w*sum(integral(f,p) for f,p in zip(coefs[i],[0]+2*powers[:4]))
        lam+=w*sum(integral(f,p) for f,p in zip(adjcoefs[i],[0]+2*powers))
    need(abs(lam)<R("1e-9") and abs(v)<1,"means")
    return v,lam
MV,ML=calcmeans()
V1=point(R(1),R(0))[4][2]
def powerbox(t1,t2,ex):
    return rb(t1**ex,t2**ex)
def shape(index,m,n):
    """On m <= t <= n in a local piece."""
    T=rb(m,n)
    Rv=rb(1-n,1-m)
    V=[powerbox(m,n,p) for p in powers]
    W=[powerbox(1-n,1-m,p) for p in powers]
    def plain(c,k):
        return c[0](T)+sum(c[1+i](T)*V[i]+c[1+k+i](Rv)*W[i] for i in range(k))
    return plain(coefs[index],4),plain(adjcoefs[index],7)
def cut(i,N):
    return R(Q(i,N))
def boxes(N):
    x=[cut(i,N) for i in range(N+1)]
    v=[];lam=[];f=[];p=[]
    for j in range(N):
        left=x[j];right=x[j+1]
        vals=[]
        for k,start in enumerate((R(0),l,u)):
            if left>=start+width[k] or right<=start:continue
            m=(left-start)/width[k] if left>start else R(0)
            n=(right-start)/width[k] if right<start+width[k] else R(1)
            z,la=shape(k,m,n)
            need(abs(z)<4,"regular v")
            if j<2 or j>=N-3:
                need(abs(la-ML)<6,"endpoint lambda")
            if k==0 and j>0:
                F=powerbox(left,right,-b)
                z+=F**2/A
                la+=2*F*(J0-I0*F/A)/A
            if k==2 and j<N-1:
                G=powerbox(1-right,1-left,-b)
                la+=G*(J0-I0*G/A)/A
            vals.append((z,la-ML))
        z,la=vals[0]
        for zz,ll in vals[1:]:
            z=z.union(zz)
            la=la.union(ll)
        v.append(z)
        lam.append(la)
        if j:
            F=powerbox(left,right,-true_b).max(true_C)
            f.append(F);p.append(F**2)
        else:f.append(R(0));p.append(R(0))
    return v,lam,f,p
def singular(N,v,la):
    """First-cell averages involving v and lambda."""
    x=cut(1,N)
    def avg(t):
        return moment(t,x)*N
    vc=1/A; lc=-2*I0/A**2; ld=2*J0/A
    av=vc*avg(s)+v[0]
    al=lc*avg(s)+ld*avg(b)+la[0]
    vv=vc**2*avg(2*s)+2*vc*avg(s)*v[0]+v[0]**2
    vl=vc*lc*avg(2*s)+vc*ld*avg(3*b)+vc*avg(s)*la[0]+v[0]*al
    ll=lc**2*avg(2*s)+2*lc*ld*avg(3*b)+ld**2*avg(s)
    ll0=ll+2*la[0]*(lc*avg(s)+ld*avg(b))+la[0]**2
    ll1=ll/4+la[-1]*(lc*avg(s)+ld*avg(b))+la[-1]**2
    vv2=(vv+sum(y**2 for y in v[1:]))/N
    ll2=(ll0+ll1+sum(y**2 for y in la[1:-1]))/N
    return av,al,vv,vl,vv2,ll2
if __name__=="__main__":
    print(MV,ML,V1)
    N=2048
    v,la,f,p=boxes(N)
    print("pieces",v[0],la[0],v[-1],la[-1])
    print(singular(N,v,la))
    for i in (1,2,3,22,100,512,682,1024,1364,1450,2046):
        print(i,v[i],la[i])
