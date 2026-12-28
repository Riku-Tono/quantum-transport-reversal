"""First variation of H at a fixed exponent. Usage in README.md."""
import sys
from pathlib import Path
from shape import p,R,Q,s,b,a,q,u,C,A,Ad,M4,require,run

def constants():
    strip=R("2.4")
    require((strip/2).cos()>R(1)/3,"strip")
    def trap(bound,h):
        return 2*bound/((2*R.pi()*strip/h).exp()-1)
    def tail(bound,g,limit):
        return 4*bound*(-(1-g)*limit).exp()/(1-g)
    x,y=R(".165"),R(".28")
    inner=trap(10**11,y)+tail(10000,s,265*y)
    r=trap(10**18,x)+tail(10**16,0,640*x)
    h=trap(10**18,x)+tail(10**5,3*b,640*x)
    m=trap(10**18,x)+tail(10**5,b,640*x)
    print("quadrature bounds",*(z.str(10) for z in (inner,r,h,m)))
    require(inner<R("2e-12") and r<R("1e-20") and h<R("1e-8") and m<R("1e-20"),"tail or strip")
    require((2/R(".33"))**(2*s)*(x+1+1/(1-2*s))<100,"weighted moment")
    require(C<R("1.1") and R("1.8")<A<2 and M4<13 and Ad<1 and all(d>R(".33") for d in p.width),"profile")

def verify(v2,v1,d2,d1,h):
    norm=lambda z: ((abs(z).abs_upper().sqrt()+R("2e-11"))**2+R("1e-20")).sqrt()
    e = norm(v2)
    g = norm(d2)+2*e
    e1=(abs(v1).abs_upper()+R("2e-12")+M4.sqrt()*e)/A
    g1=(abs(d1).abs_upper()+R("2e-12")+M4.sqrt()*(g+2*e)+Ad*e1)/A
    Z=(M4-A**2).sqrt()
    Zd=2*C*C*(1-u).sqrt()+2*Z
    err=(C**3/q)*((g1+3*e1)/q+4*(g+3*e)/a.sqrt()+3*e*(2*Z+e)+2*(g*(Z+e)+Zd*e))
    Ht=h+R(0,err+R("5e-8"))
    Hu=-(b/u)*Ht
    print("norm errors v, w and endpoint errors",*(z.str(9) for z in (e,g,e1,g1)))
    print("variational error",err.str(9))
    for key,val in (("H_t",Ht),("H_u",Hu)):
        print(key,"lower",val.lower().str(13),"upper",val.upper().str(13))
    lo,hi={"a":("-7.022e-6","-6.974e-6"),"b":("2.575e-6","2.623e-6"),
           "c":("4.4955e-4","4.4961e-4")}[p.label]
    require(R(lo)<Hu<R(hi),"sign")
    print("PASS",p.label)

if __name__=="__main__":
    constants()
    if "--saved" in sys.argv[2:]:
        text=Path(__file__).with_name("sums_"+p.label+".txt").read_text("ascii")
        print(text.rstrip())
        require(text.splitlines()[0]==f"b = {p.b0} u = {p.u0}","file label")
        values={line.split(" ",1)[0]:R(line.split(" ",1)[1]) for line in text.splitlines() if " [" in line}
        verify(*(values[k] for k in ("V2","V1","D2","D1","H'")))
    else:
        verify(*run())
