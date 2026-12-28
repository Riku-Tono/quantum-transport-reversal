"""Certified first variation at the specified breakpoint. See README.md."""
from time import perf_counter
import kernel as p
R,Q=p.R,p.Q
b,s,a,q,u,C,C2,A,M4,O,I1=p.b,p.s,p.a,p.q,p.u,p.C,p.C2,p.A,p.M4,p.zero,p.one
Ad=2*C2*(1-u)
dc=p.dc
r0=p.r0

def require(ok, label):
    if not ok:
        raise ArithmeticError(label)

def Gpair(x,y,X,Y,i,j,d,m,g0):
    G = p.Gx(x,y,X,Y,i,j,d,m)
    if j<2:
        return G,O
    if i<2:
        return G,G-g0
    return G,G-g0+C2*(x*y-u*(u+d))

def inner(t,r,X,rule):
    xx,rx,fx,gx,vx,rvx,hx,kx,wx,rwx = X
    Z, Zd, J, Jd, W, Wd = [[O]*6 for _ in range(6)]
    for v,w,P in rule:
        D = r*v
        dc1 = t+r*w
        yy,ry,fy,gy,vy,rvy,hy,ky,wy,rwy = p.point(t+D,r*w)
        tab = p.build_dist(t,r,D,dc1,t+D,r*w)
        for i in range(3):
            for j in range(3):
                l = j-i+2
                dist,ks,fd,ef,m,g0 = tab[i][j]
                pw = P*p.width[j]
                if i>j: ef=-ef
                if j>=i:
                    g1,h1 = Gpair(xx[i],yy[j],hx[i],hy[j],i,j,dist,m,g0)
                    g2,h2 = Gpair(ry[j],rx[i],ky[j],kx[i],2-j,2-i,dist,m,g0)
                else:
                    g1,h1 = Gpair(yy[j],xx[i],hy[j],hx[i],j,i,dist,m,g0)
                    g2,h2 = Gpair(rx[i],ry[j],kx[i],ky[j],2-i,2-j,dist,m,g0)
                tail = int(l==4)
                z = pw*ks
                Z[i] += z*vy[j]
                Z[5-i] += z*rvy[j]
                Zd[i] += z*(wy[j]+2*tail*vy[j])
                Zd[5-i] += z*(rwy[j]+2*tail*rvy[j])
                j1,j2 = pw*ef*fy[j],pw*ef*gy[j]
                J[i] += j1
                J[5-i] -= j2
                Jd[i] += (tail+(j==2))*j1
                Jd[5-i] -= (tail+(j==0))*j2
                k = pw*fd*(g2-g1)
                kd = pw*fd*(h2-h1)+tail*k
                W[i] += k*(vx[i]-vy[j])
                W[5-i] -= k*(rvx[i]-rvy[j])
                Wd[i] += kd*(vx[i]-vy[j])
                Wd[5-i] -= kd*(rvx[i]-rvy[j])
    return [[v*r for v in row] for row in (Z,Zd,J,Jd,W,Wd)]

def run():
    start = perf_counter()
    print("b =",p.b0,"u =",p.u0,flush=True)
    outer = list(p.mesh(840,R(Q(145,1000))))
    rule = list(p.mesh(350,R(Q(24,100))))
    end = lambda co:p.trial(co[2],I1,O,p.fr(I1),p.fr(O))
    v1,w1 = end(p.coefs),end(dc)
    e1 = A*v1-C2+A
    d1 = A*w1+Ad*v1-2*C2+Ad
    rows = []
    for k,(t,r,P) in enumerate(outer):
        X = p.point(t,r)
        rows.append((X,inner(t,r,X,rule)))
        if k%200==0:
            print(k,round(perf_counter()-start,2),flush=True)
    h_trial = w_trial = i_trial = O
    V2 = D2 = B = T = E = W = mass = corr = O
    for k,(t,r,P) in enumerate(outer):
        X,row = rows[k]
        xx,rx,fx,gx,vx,rvx,hx,kx,wx,rwx = X
        for i in range(3):
            wt = P*p.width[i]
            z,zd,j,jd,h,hd = (z[i]+z1[i+3] for z,z1 in zip(row,rows[-1-k][1]))
            diag = p.degree(xx[i],i)+p.degree(rx[i],2-i)
            ddiag = Ad*(r,O,t)[i]
            V2 += wt*(diag*vx[i]-z+A-fx[i]**2)**2
            res = diag*wx[i]+ddiag*vx[i]-zd+Ad-2*C2*(i==2)
            D2 += wt*res**2
            B += wt/2*C*fx[i]*gx[i]*(1+(i!=1))
            g0 = ((p.h*t if i==1 else p.h+p.l*t)*u)**q/q if i>0 else O
            g = p.G1(xx[i],rx[i],hx[i],i,t)
            tx = gx[i]*g
            td = gx[i]*(g-g0+(i==0)*g+(C2*(xx[i]-u*(u+rx[i])) if i==2 else O))
            if p.side:
                h_trial += wt*(C*fx[i]*gx[i]/2+tx*(vx[i]-v1)+fx[i]*j*(2*vx[i]-rvx[i]))
                w_trial += wt*vx[i]*h
                i_trial += wt*tx
            T += wt*(td*(vx[i]-v1)+tx*(wx[i]-w1))
            E += wt*fx[i]*((jd+(i==2)*j)*(2*vx[i]-rvx[i])+j*(2*wx[i]-rwx[i]))
            W += wt*(2*wx[i]*h+vx[i]*hd)
            mass += wt*(td+2*r0*tx)
            corr += wt*xx[i]**(-2*s)
    W += mass*(1/(1-2*s)-corr)/A**2
    for t,r,P in rule:
        X = p.point(t,r)
        for i,(w,v,g) in enumerate(zip(X[8],X[4],X[3])):
            e1 -= P*p.width[i]*v*g*g
            d1 -= P*p.width[i]*(w+2*(i==0)*v)*g*g
    H = B+T+E-W
    for k,h in zip(("V2","V1","D2","D1","B'","T'","E'","Q'","mass","H'"),(V2,e1,D2,d1,B,T,E,W,mass,H)):
        print(k,h.str(18))
    if p.side:
        base=h_trial-w_trial-i_trial*(1/(1-2*s)-corr)/A**2
        print('I',i_trial.str(18))
        print('H',base.str(18))
        return V2,e1,D2,d1,H,base
    return V2,e1,D2,d1,H

if __name__ == "__main__":
    run()
