"""Explicit finite signs via the signed right-endpoint quadrature deficit."""
from certify import z,R,check,target,slope,show,require
def deficit(p,M=512):
    # Trapezoid minus integral on each remaining unit interval <= integral |f''|/8.
    finite=R(M)**(1-p)/(1-p)-sum(R(j)**(-p) for j in range(1,M+1))
    tail=R(M)**(-p)/2
    err=p*R(M)**(-1-p)/8
    return finite+tail+R(-err/2,err/2)
def parameters(x,H,I,d):
    require(R(".229634852894")<x<R(".229634852896"),"slope validity")
    p=4*x
    r=1-p
    A=z.u**(-2*x)*(z.u/(1-2*x)+1-z.u)
    mass=I+R(0,27*abs(x-z.b))
    coefficient=mass*deficit(p)/A**2
    base=H+(z.b-x)*d
    show("H at exponent "+x.str(29),base)
    show("leading coefficient",coefficient)
    require(base<0 and coefficient>3,"negative continuum, positive correction")
    low=(coefficient.lower()/(-base.lower()))**(1/r.upper())
    high=(coefficient.upper()/(-base.upper()))**(1/r.lower())
    print("nominal log2 m", (low.log()/R(2).log()).str(12), (high.log()/R(2).log()).str(12))
    print("nominal m",low.str(12),high.str(12))
    return base,coefficient,r,R(".5")-x
def signs(v,low,high):
    H,c,r,d=v
    # H_m is squeezed between H+c m^-r +/- 151000 m^-d.
    # Lower envelope viewed as a function of m^-r is concave.
    require(0<r<d and 2**86<=low<high,"window")
    def lo(m):
        return H+c*R(m)**(-r)-151000*R(m)**(-d)
    def ntext(m):
        if m.bit_count()==1:
            return f"2^{m.bit_length()-1}"
        return f"{m//10**238}*10^238" if m%10**238==0 else str(m)
    left=lo(2**86)
    show("low endpoint n=2^86",left)
    right=lo(low)
    show(f"lower at n={ntext(low)}",right)
    upper=H+c*R(high)**(-r)+151000*R(high)**(-d)
    show(f"upper for n >= {ntext(high)}",upper)
    require(left>0 and right>0 and upper<0,"finite signs")
    return right,upper
if __name__=="__main__":
    check()
    H,I=target()
    d=slope()
    root=z.b+H/d
    show("root",root)
    old=R(".22963485289499073204994")
    new=R(".2296348528949907320493447")
    sharp=R(".229634852894990732049344665")
    lo=R(".229634852894990732049343711")
    require(lo<root<sharp,"fixed break")
    require(R(".229634852894990732049321511")<root-R("2.22e-23"),"J minimum")
    left,right=signs(parameters(old,H,I,d),935*10**238,955*10**238)
    require(935*10**238>2**800 and 955*10**238<2**801,"old thresholds")
    left,right=signs(parameters(new,H,I,d),2**913,2**1000)
    require(right < R("-1e-24"),"new margin")
    left,right=signs(parameters(sharp,H,I,d),2**913,2**1060)
    require(right < R("-6e-27"),"sharp margin")
    print("PASS fixed break and minimum on J, old and new finite windows")
