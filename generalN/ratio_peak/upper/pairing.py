"""New adjoint times the primal residual. Reuse the primal coefficient table."""
from time import perf_counter
from refined import p,R,Q,home
import sys
def rule():
    for v,w,P in p.mesh(890,R(Q(157,1000))):
        yield v,w,P,p.l*P,p.h*P,(p.l*v)**(-p.s),(p.h*v)**(-p.s),p.fr(w)
def inner(t,r,nodes):
    l,h,s=p.l,p.h,p.s
    res=[p.zero]*6
    rc=r**(-s)
    rp=p.fr(r)
    for v,w,P,Pl,Ph,al,ah,wp in nodes:
        d=r*v
        y,b=t+d,r*w
        U=p.fr(y)
        V=tuple(xx*yy for xx,yy in zip(rp,wp))
        z0,z1,z2=(p.trial(c,y,b,U,V) for c in p.coefs)
        a0,a1,a2=(p.trial(c,b,y,V,U) for c in p.coefs[::-1])
        z0+=(l*y)**(-s)/p.A
        a2+=(l*b)**(-s)/p.A
        da=rc*al
        db=rc*ah
        ca=(h+l*(t+r*w))**(-s)
        dc=(l*r+h*y)**(-s)
        xc=(l*t+h*b)**(-s)
        de=(h*r+l*y)**(-s)
        xe=(h*t+l*b)**(-s)
        res[0]+=Pl*(da*z0+p.C2*z2)+Ph*dc*z1
        res[1]+=Pl*(xe*z0+de*z2)+Ph*db*z1
        res[2]+=Pl*(ca*z0+da*z2)+Ph*xc*z1
        res[3]+=Pl*(ca*a0+da*a2)+Ph*xc*a1
        res[4]+=Pl*(xe*a0+de*a2)+Ph*db*a1
        res[5]+=Pl*(da*a0+p.C2*a2)+Ph*dc*a1
    return [z*r for z in res]
def evaluate():
    outer=list(p.mesh(940,R(Q(143,1000))))
    nodes=list(rule())
    start=perf_counter()
    corr=p.zero
    for k in range(941):
        pair=(k,len(outer)-1-k) if k<940 else (k,)
        rows=[inner(*outer[j][:2],nodes) for j in pair]
        for a,j in enumerate(pair):
            t,r,P=outer[j]
            X=p.point(t,r)
            lam=p.adjoint(t,r,X)
            for i in range(3):
                diag=p.degree(X[0][i],i)+p.degree(X[1][i],2-i)
                V=diag*X[4][i]+p.A-X[2][i]**2-rows[a][i]-rows[-1-a][i+3]
                corr+=P*p.width[i]*lam[i]*V
        if k%25==0:
            print(k,round(perf_counter()-start,1),flush=True)
    return f"b {p.b0} u {p.u0}\ncorr {corr.str(36)}\n"
if __name__=="__main__":
    data=evaluate()
    print(data)
    if "--save" in sys.argv:
        (home/"pairing.txt").write_text(data,encoding="ascii")
