"""Enclose H_tt-2H_t for the tail-height variation on the entire certified rectangle."""
from time import perf_counter
from pathlib import Path
import kernel as p
R,Q=p.R,p.Q
b,s,a,q,u,C,C2,A,M4,O,I1=p.b,p.s,p.a,p.q,p.u,p.C,p.C2,p.A,p.M4,p.zero,p.one
Ad=2*C2*(1-u)
r0,r2=p.r0,p.r2

def require(ok, label):
    if not ok:
        raise ArithmeticError(label)

def pair(x,y,X,Y,i,j,d,m,g0):
    G = p.Gx(x,y,X,Y,i,j,d,m)
    if j<2:
        return G,O,O
    j2=C2*(x*y-u*(u+d)) if i==2 else O
    return G,G-g0+j2,g0-G+j2

def inner(t,r,X,rule):
    xx,rx,fx,gx,vx,rvx,hx,kx,wx,rwx,ox,rox = X
    Z, Zd, Zo, J, Jd, Jo, W, Wd, Wo, Ww = [[O]*6 for _ in range(10)]
    for v,w,P in rule:
        D = r*v
        dc1 = t+r*w
        yy,ry,fy,gy,vy,rvy,hy,ky,wy,rwy,oy,roy = p.point(t+D,r*w)
        tab = p.build_dist(t,r,D,dc1,t+D,r*w)
        for i in range(3):
            for j in range(3):
                dist,ks,fd,ef,m,g0 = tab[i][j]
                pw = P*p.width[j]
                if i>j: ef=-ef
                if j>=i:
                    g1,h1,b1 = pair(xx[i],yy[j],hx[i],hy[j],i,j,dist,m,g0)
                    g2,h2,b2 = pair(ry[j],rx[i],ky[j],kx[i],2-j,2-i,dist,m,g0)
                else:
                    g1,h1,b1 = pair(yy[j],xx[i],hy[j],hx[i],j,i,dist,m,g0)
                    g2,h2,b2 = pair(rx[i],ry[j],kx[i],ky[j],2-i,2-j,dist,m,g0)
                tail = int(j-i==2)
                z = pw*ks
                Z[i] += z*vy[j]
                Z[5-i] += z*rvy[j]
                Zd[i] += z*(wy[j]+2*tail*vy[j])
                Zd[5-i] += z*(rwy[j]+2*tail*rvy[j])
                Zo[i] += z*(oy[j]+4*tail*wy[j])
                Zo[5-i] += z*(roy[j]+4*tail*rwy[j])
                j1,j2 = pw*ef*fy[j],pw*ef*gy[j]
                l1,l2 = tail+(i==2)+(j==2),tail+(i==0)+(j==0)
                J[i] += j1
                J[5-i] -= j2
                Jd[i] += l1*j1
                Jd[5-i] -= l2*j2
                Jo[i] += l1*(l1-2)*j1
                Jo[5-i] -= l2*(l2-2)*j2
                k = pw*fd*(g2-g1)
                kd = pw*fd*(h2-h1)
                ko = pw*fd*(b2-b1)+tail*(2*kd-k)
                kd += tail*k
                W[i] += k*(vx[i]-vy[j])
                W[5-i] -= k*(rvx[i]-rvy[j])
                Wd[i] += kd*(vx[i]-vy[j])
                Wd[5-i] -= kd*(rvx[i]-rvy[j])
                Wo[i] += ko*(vx[i]-vy[j])
                Wo[5-i] -= ko*(rvx[i]-rvy[j])
                Ww[i] += k*(wx[i]-wy[j])
                Ww[5-i] -= k*(rwx[i]-rwy[j])
    return [[v*r for v in row] for row in (Z,Zd,Zo,J,Jd,Jo,W,Wd,Wo,Ww)]

def run(no=400,ni=225,step=Q(21,100),inside=Q(28,100),write=False):
    start = perf_counter()
    print("b =",b,"u =",u,flush=True)
    outer = list(p.mesh(no,R(step)))
    rule = list(p.mesh(ni,R(inside)))
    end = lambda co:p.trial(co[2],I1,O,p.fr(I1),p.fr(O))
    v1,w1,o1 = end(p.coefs),end(p.dc),end(p.oc)
    e1 = A*v1-C2+A
    d1 = A*w1+Ad*v1-2*C2+Ad
    r1 = A*o1+2*Ad*w1
    rows = []
    for k,(t,r,P) in enumerate(outer):
        X = p.point(t,r)
        rows.append((X,inner(t,r,X,rule)))
        if k%100==0:
            print(k,round(perf_counter()-start,2),flush=True)
    V2 = D2 = O2 = B = T = E = W = mass = corr = O
    for k,(t,r,P) in enumerate(outer):
        X,row = rows[k]
        xx,rx,fx,gx,vx,rvx,hx,kx,wx,rwx,ox,rox = X
        for i in range(3):
            wt = P*p.width[i]
            z,zd,zo,j,jd,jo,h,hd,ho,hw = (z[i]+z1[i+3] for z,z1 in zip(row,rows[-1-k][1]))
            diag = p.degree(xx[i],i)+p.degree(rx[i],2-i)
            ddiag = Ad*(r,O,t)[i]
            V2 += wt*(diag*vx[i]-z+A-fx[i]**2)**2
            D2 += wt*(diag*wx[i]+ddiag*vx[i]-zd+Ad-2*C2*(i==2))**2
            O2 += wt*(diag*ox[i]+2*ddiag*wx[i]-zo)**2
            B -= wt/2*C*fx[i]*gx[i]*(i==1)
            g0 = ((p.h*t if i==1 else p.h+p.l*t)*u)**q/q if i>0 else O
            g = p.G1(xx[i],rx[i],hx[i],i,t)
            g2 = C2*(xx[i]-u*(u+rx[i])) if i==2 else O
            tx = gx[i]*g
            td = gx[i]*(g-g0+g2)
            to = gx[i]*(g0-g+g2)+(i==0)*(2*td-tx)
            td += (i==0)*tx
            T += wt*(to*(vx[i]-v1)+2*td*(wx[i]-w1)+tx*(ox[i]-o1))
            E += wt*fx[i]*(jo*(2*vx[i]-rvx[i])+2*jd*(2*wx[i]-rwx[i])+j*(2*ox[i]-rox[i]))
            W += wt*(2*ox[i]*h+4*wx[i]*hd+2*wx[i]*hw+vx[i]*ho)
            mass += wt*(to+4*r0*td+6*r0*r0*tx)
            corr += wt*xx[i]**(-2*s)
    W += mass*(1/(1-2*s)-corr)/A**2
    for t,r,P in rule:
        X = p.point(t,r)
        for i,(v,w,c,g) in enumerate(zip(X[4],X[8],X[10],X[3])):
            e1 -= P*p.width[i]*v*g*g
            d1 -= P*p.width[i]*(w+2*(i==0)*v)*g*g
            r1 -= P*p.width[i]*(c+4*(i==0)*w)*g*g
    H = B+T+E-W
    data=zip(("V2","V1","D2","D1","O2","O1","B","T","E","Q","mass","H"),(V2,e1,D2,d1,O2,r1,B,T,E,W,mass,H))
    msg='\n'.join(f'{k} {v.str(19)}' for k,v in data)
    print(msg)
    if write:
        require((no,ni,step,inside)==(400,225,Q(21,100),Q(28,100)),"mesh")
        Path(__file__).with_name("sums.txt").write_text(msg+'\n',encoding='ascii')
    return V2,e1,D2,d1,O2,r1,H

if __name__=="__main__":
    import sys
    if '--quick' in sys.argv[1:]:
        run(55,40,Q(72,100),Q(74,100))
    else:
        run(write='--save' in sys.argv[1:])
