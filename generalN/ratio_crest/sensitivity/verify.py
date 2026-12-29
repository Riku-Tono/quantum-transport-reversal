"""Certified sign of the sensitivity on the entire open interval at u_*.
This verifier uses enclosing balls and 64-bit integer arithmetic. See README.md.
"""
import numpy as np, csv
from mesh import (Q,R,A,V1,true_u,true_A,true_C,true_b,true_I,need,boxes,singular,cut,
                  J0,I0,width,point,a,b,s,q,rb,Path,moment,MV)
S=2**18
def lo(x):return int(((S*x).lower().floor()).unique_fmpz())
def hi(x):return int(((S*x).upper().ceil()).unique_fmpz())
def bounds(x):
    return (lo(x),hi(x))
def vec(x):
    return (np.array([lo(t) for t in x],dtype='int64'),np.array([hi(t) for t in x],dtype='int64'))
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def sub(x,y):return (x[0]-y[1],x[1]-y[0])
def neg(x):return (-x[1],-x[0])
def pos(x):return (np.maximum(0,x[0]),np.maximum(0,x[1]))
def scale(x,n):return (x[0]*n,x[1]*n)
def mul(x,y):
    a,b=x; c,d=y
    ac=a*c;ad=a*d;bc=b*c;bd=b*d
    return (np.minimum(np.minimum(ac,ad),np.minimum(bc,bd))//S,
            (np.maximum(np.maximum(ac,ad),np.maximum(bc,bd))+S-1)//S)
def sq(x):
    a,b=x
    return ((np.maximum(0,np.maximum(a,-b))**2)//S,
            (np.maximum(-a,b)**2+S-1)//S)
def stretch(x):
    return (np.minimum(x[0][:-1],x[0][1:]),np.maximum(x[1][:-1],x[1][1:]))
def at(x,i):return (x[0][i],x[1][i])
def part(x,i,j):return (x[0][i:j],x[1][i:j])
def rev(x):return (x[0][::-1],x[1][::-1])
def upper(x):return np.maximum(-x[0],x[1])
def dyad(i,n):return (i*(S//n),(i+1)*(S//n))
def triangle(N):
    v,la,f,p=boxes(N)
    av,al,vv,vl,v2,l2=singular(N,v,la)
    need(abs(MV)<R(".35") and abs(V1-MV)<2,"mean and endpoint")
    print("L2 squares and first cell",v2,l2,v[0],la[0],la[-1],flush=True)
    need(v2<4 and l2<9 and abs(v[0])<3 and abs(la[0])<6 and abs(la[-1])<6,"norms")
    need(N in (1024,2048,4096,8192),"mesh")
    h=cut(1,N)
    coeff=true_I/true_A
    f[0]=moment(true_b,h)*N
    F=vec(f)
    P=vec(p)
    vt=vec(v)
    lam=vec(la)
    # v has a positive singular term, lambda at both endpoints is corrected below.
    vt[0][0]=lo(v[0]+h**(-s)/A)
    vt[1][0]=vt[0][0]
    need(all(np.max(upper(x))<100*S for x in (vt,lam,P,F)),"bounds")
    need(np.min(vt[0])>=-S and np.max(vt[1][-2:])<=0,"lower v")
    Y=sub(scale(vt,2),rev(vt))
    # For Y(0) use only lower endpoints; for Y(1) only upper endpoints.
    FF=stretch(F)
    VV=stretch(vt)
    LL=stretch(lam)
    # Last fractional pair in d+t. For w in cell N-1 use only the upper bound for Y.
    YY=stretch(Y)
    fw=(np.r_[FF[0],F[0][-1]],np.r_[FF[1],F[1][-1]])
    yw=np.r_[YY[1],Y[1][-1]]
    irow=np.arange(N,dtype='int64')
    xx=dyad(irow,N)
    # J[i,j] is a lower bound, multiplied by S.
    J=np.zeros((N,N),dtype='int64')
    D=np.zeros((N,5),dtype='int64')
    firstbound=hi((abs(la[-1]).upper()*h+J0*moment(b,h)/A+I0*moment(s,h)/A**2)*N)
    need(firstbound<200*S,"right endpoint adjoint")
    for i in range(N-1):
        n=N-i
        j=np.arange(n,dtype='int64')
        if i>0:
            # C_d(x)=(v(x)-v(x+d))^2, times S in each cell, last may be partial.
            De=sub(part(vt,0,n-1),part(VV,i,N-1))
            C=sq(De)
            y=at(VV,i)
            C0=add(sub(bounds(vv),scale(mul(bounds(av),y),2)),sq(y))
            gap=sub(at(vt,n-1),at(vt,N-1))
            C[0][0]=max(0,C0[0]);C[1][0]=C0[1]
            c_lo=np.r_[0,np.cumsum(C[0]),np.sum(C[0])]
            c_hi=np.r_[0,np.cumsum(C[1]),np.sum(C[1])+sq(gap)[1]]
            # cancel common part of the two integrals of C_d
            t=np.minimum(j+1,n-j)
            m=np.maximum(j+1,n-j)
            R0=(c_hi[t]-np.maximum(0,c_lo[n-1]-c_lo[m])+N-1)//N
            R0=np.minimum(16*S,R0)
        else:
            R0=16*S
        # Bound J(d,t). Where d=0 or t=0 cells only one singular factor is averaged.
        ztail=vt[0][N-1-i]-hi(V1)-R0
        d=dyad(i,N)
        mult=add(d,scale(part(xx,0,n),2))
        K=mul(mult,(ztail,ztail))[0]
        ydif=Y[0][:n]-yw[i:]
        E=mul(d,(ydif,ydif))[0]
        ff=mul(mul(at(F,i),part(F,0,n)),part(fw,i,N))
        J[i,:n]=mul(ff,(K+E,K+E))[0]
        if i==0: J[0,0]=J[0,-1]=0
        J[i,n-1]=min(0,J[i,n-1])
        if i<2 or n<4:continue
        # Lambda-difference integral, upper bound first cell by the exact moments.
        Z=at(VV,i); L=at(LL,i)
        D0=add(sub(sub(bounds(vl),mul(bounds(av),L)),mul(bounds(al),Z)),mul(Z,L))
        regular=mul(part(De,1,n-2),sub(part(lam,1,n-2),part(LL,i+1,N-2)))
        # Last two cells: integrate absolute lambda(x+d) at the endpoint.
        vgap=upper(sub(at(VV,n-2),at(VV,N-2)))
        DL=(vgap*(2*upper(at(LL,n-2))+upper(at(lam,N-2))+firstbound)+S-1)//S
        Lupper=(D0[1]+int(regular[1].sum())+DL+N-1)//N
        mass=mul(bounds(true_C),mul(at(F,i),at(F,N-1-i)))
        term=sub(at(lam,i),mul(bounds(coeff),sub(sub(at(vt,N-1-i),(S,S)),bounds(V1))))
        D[i,0]=mass[0]+scale(mul(at(P,i),sub(term,(Lupper,Lupper))),2)[0]
        D[i,4]=Lupper
    D[:,1]=J.sum(axis=1)//N
    D[:,2]=J.sum(axis=0)//N
    for k in range(2,N-3):
        # r in cell k. d in [0,(k-1)/N], then t=r-d in [0,h], then a partial [h,2h].
        i=np.arange(k-1,dtype='int64')
        reg=np.minimum(J[i,k-i-1],J[i,k-i]).sum()
        edge=min(J[k-1,0],J[k,0])+min(0,J[k-1,1])
        D[k,3]=(reg+edge)//N
    return D


def tail_checks(N):
    left=cut(2,N)
    right=cut(3,N)
    def left_cost(L):
        return (-R("1.2")*moment(R(".918"),L)
              +7*moment(R(".69"),L)+80*moment(R(".46"),L)+600*moment(R(".23"),L))
    print("left budget",left_cost(left),"tiny",left_cost(R("1e-24")))
    need(left_cost(left)<-1 and left_cost(R("1e-24"))<-R(".1"),"left")
    need(6000*R("1e-24")**R(".228")<1,"tiny")
    tip=R("1.1")*(530*right+R("4.8")*moment(R(".46"),right))+100*right+2*moment(R(".23"),right)
    print("right integral budget",tip)
    need(tip<R(".42"),"right")
    need(2*true_I*true_C**2/true_A-R(".93")>R(".44"),"endpoint")
    need(2*true_I/true_A**2>R(".6"),"true asymptotic")
    need(2*I0/A**2>R(".6") and 2*J0/A<1 and 1/A<R(".54"),"leading terms")
    need(abs(V1)<1 and true_I/true_A<R(".6") and true_C**2<R("1.21"),"coefficients")
    need(2*true_b< R(".46") and true_b>R(".2295"),"exponent")
    need(2*true_b>s-R(".000001") and true_b<=b+R(".000001"),"powers")
    need(R(1)-right>R(".99"),"right range")

def certify(D,N,write):
    lower=D[:,:4].sum(axis=1)
    k=int((true_u*N).floor().unique_fmpz())
    # On [0.65,0.68] a pointwise lower bound for the trial density.
    ll=N*65//100
    rr=(N*68+99)//100
    print("center",k,"trial density floor",int(lower[ll:rr].min())/S)
    need(int(lower[ll:rr].min())*2>3*S,"pointwise center")
    # Distance outside [0.65,0.68] is > .01. Integrate inwards from the enclosing cell.
    left=np.cumsum(lower[:k][::-1])[::-1]
    right=np.cumsum(lower[k+1:])
    need(left[2:ll+1].min()>S*N//100,"left margin")
    need(right[rr-k-2:N-3-k-1].min()>S*N//100,"right margin")
    print("left integral floor",int(left[2:ll+1].min())/S/N)
    print("right integral floor",int(right[rr-k-2:N-3-k-1].min())/S/N)
    print("selected r, trial density lower, integral lower to inner cell boundary")
    for i in (2,N//100,N//10,N//4,N//2,ll,k,rr,N*3//4,N*9//10,N-4):
        val=left[i] if i<k else right[i-k-2] if i>k+1 else 0
        print(i/N,int(lower[i])/S,int(val)/S/N)
    if write:
        with Path(__file__).with_name("density.csv").open("w",newline="",encoding="ascii") as stream:
            out=csv.writer(stream,lineterminator="\n")
            out.writerow(["cell","single","d","t","w","lower","cross_upper"])
            for i in range(2,N-3):
                out.writerow([i,*D[i,:4],lower[i],D[i,4]])
    print("PASS signed integral bounds on all",N-5,"closed cells")

if __name__=="__main__":
    import sys
    N=8192
    print("N",N,"S",S,flush=True)
    tail_checks(N)
    D=triangle(N)
    certify(D,N,"--save" in sys.argv)
