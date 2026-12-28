"""Prove uniqueness of the zero of S in the range [0,0.23]."""
from expansion import A, Q, core, third_bracket, BASE, ctx
import csv
from flint import arb_poly as Poly


def panel(lo,hi,deriv,level):
    c,h = Q(lo+hi,2000),Q(hi-lo,2000)
    if c-4*h < Q(-45,1000) or c+4*h > Q(245,1000) or h>Q(15,1000):
        raise ArithmeticError("circle")
    m=10
    xs=[Q(2*j+1-m,m) for j in range(m)]
    omega=Poly.from_roots([A(t) for t in xs])
    dw=omega.derivative()
    center=Poly()
    errors=[]
    for t in xs:
        b=c+h*t
        core["expand"].cache_clear()
        y=third_bracket(b,level)
        L=Poly.from_roots([A(u) for u in xs if u!=t])*(1/dw(A(t)))
        center += y.mid()*L
        errors.append(((L.derivative() if deriv else L),y.rad()))
    if deriv:
        center=center.derivative()
    result=None
    for j in range(256):
        u=A(Q(j-128,128)).union(A(Q(j-127,128)))
        v=center(u)
        rem=A(4000)/3**(m+1)
        rem *= (abs(dw(u))+abs(omega(u))/3 if deriv else abs(omega(u)))
        err=rem+sum(abs(L(u))*r for L,r in errors)
        v+=A(0,err)
        if deriv:
            v/=A(h)
        result=v if result is None else result.union(v)
    return result


def main():
    ctx.dps=72
    core["certify"].__globals__["N"]=152
    cuts=(0,30,60,90,120,140,160,180,200,210,220,230)
    with (BASE/"results"/"third_unique.csv").open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(["lower_milli","upper_milli","function","basis_level","min","max"])
        for a,b in zip(cuts,cuts[1:]):
            deriv=a>=140
            for level in [2,3]:
                val=panel(a,b,deriv,level)
                print(a,b,deriv,level,val.lower().str(10),val.upper().str(10),flush=True)
                if val > 0 if deriv else val < 0:
                    break
            else:
                raise ArithmeticError((a,b,"panel sign"))
            w.writerow([a,b,"S'" if deriv else "S",level,val.lower().str(10),val.upper().str(10)])
    print("PASS S<0 on [0,.14], S'>0 on [.14,.23]")


if __name__ == "__main__":
    main()
