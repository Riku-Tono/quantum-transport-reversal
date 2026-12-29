"""Auxiliary bound for the residual of the adjoint trial in quad.py."""
from pathlib import Path
from time import perf_counter
import argparse
from quad import (R,Q,G1,Gx,zero,one,point,adjoint,mesh,degree,build_dist,width,A,I0,s,C2,
                  b0,u0,inner_n,outer_n,outer_step)
approx_n=635
approx_step=R(Q(163,1000))
sub_n=240
sub_step=R(Q(248,1000))

def mass():
    tot=zero
    for t,r,p in mesh(outer_n,outer_step):
        X=point(t,r)
        xx,rx,fx,gx,zx,zrx,hx,kx=X
        tot+=p*sum(width[i]*gx[i]*G1(xx[i],rx[i],hx[i],i,t) for i in range(3))
    return tot

def inner(t,r,X,rule):
    xx,rx,fx,gx,zx,zrx,hx,kx=X
    Z=[zero]*6
    J=[zero]*6
    W=[zero]*6
    for v,w,p in rule:
        d=r*v
        y,cy=t+d,r*w
        yy,ry,fy,gy,zy,zry,hy,ky=point(y,cy)
        ly=adjoint(y,cy,(yy,ry,fy,gy))
        lry=adjoint(cy,y,(ry[::-1],yy[::-1],gy[::-1],fy[::-1]))[::-1]
        tab=build_dist(t,r,d,t+r*w,y,cy)
        for i in range(3):
            for j in range(3):
                dist,ks,fd,ef,m=tab[i][j]
                if j>=i:
                    g1=Gx(xx[i],yy[j],hx[i],hy[j],i,j,dist,m)
                    g2=Gx(ry[j],rx[i],ky[j],kx[i],2-j,2-i,dist,m)
                else:
                    g1=Gx(yy[j],xx[i],hy[j],hx[i],j,i,dist,m)
                    g2=Gx(rx[i],ry[j],kx[i],ky[j],2-i,2-j,dist,m)
                pw=p*width[j]
                wj=pw*fd*(g2-g1)
                W[i]+=wj*(zx[i]-zy[j])
                W[5-i]-=wj*(zrx[i]-zry[j])
                jj=pw*ef if j>=i else -pw*ef
                J[i]+=jj*fy[j]
                J[5-i]-=jj*gy[j]
                kd=pw*ks
                Z[i]+=kd*ly[j]
                Z[5-i]+=kd*lry[j]
    return [[a*r for a in v] for v in (Z,J,W)]

def evaluate(progress=False):
    start=perf_counter()
    I=mass()+R(0,R("1e-24"))
    rule=list(mesh(sub_n,sub_step))
    outer=list(mesh(approx_n,approx_step))
    S=zero
    for k in range(approx_n+1):
        pair=[k,len(outer)-1-k] if k<approx_n else [k]
        rows=[]
        for m in pair:
            t,r,p=outer[m]
            X=point(t,r)
            rows.append((X,inner(t,r,X,rule)))
        for zidx,m in enumerate(pair):
            t,r,p=outer[m]
            (xx,rx,fx,gx,zx,zrx,hx,kx),rs=rows[zidx]
            lam=adjoint(t,r,rows[zidx][0])
            rev=rows[-1-zidx][1]
            for i in range(3):
                z,j,w=(a[i]+c[i+3] for a,c in zip(rs,rev))
                jr=rev[1][2-i]+rs[1][5-i]
                e=fx[i]*j
                er=gx[i]*jr
                diag=degree(xx[i],i)+degree(rx[i],2-i)
                tx=gx[i]*G1(xx[i],rx[i],hx[i],i,t)
                residual=diag*lam[i]-z-tx-2*e+er+2*w+(I0*gx[i]**2-2*(I-I0)*xx[i]**(-s))/A
                S+=p*width[i]*residual**2
        if progress and k%25==0:
            print("pair",k,"elapsed",round(perf_counter()-start,1),flush=True)
    if progress:print("elapsed",round(perf_counter()-start,1))
    return f"b {b0} u {u0}\nI {I.str(28)}\nS {S.str(28)}\n"

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save",action="store_true")
    args=parser.parse_args()
    value=evaluate(True)
    print(value)
    if args.save:
        Path(__file__).with_name("residual.txt").write_text(value,encoding="ascii")
