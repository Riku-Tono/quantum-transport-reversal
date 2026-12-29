"""Second tail variation at u*. Use --saved for a fast replay of rounded balls."""
from shape import p,R,Q,s,b,a,q,u,C,A,Ad,M4,r0,r2,require,run
from pathlib import Path
import sys

def constants():
    require(b.contains(R(".2296348528949905")) and b.contains(R(".229634852894991")),"exponent")
    require(u.contains(R(".6661972915")) and u.contains(R(".6661972920")),"breakpoint")
    require(R(".22963")<b<R(".22964") and R(".66619")<u<R(".66620"),"reference region")
    require(abs(r0)<1 and abs(r2)<1 and C<R("1.1") and R("1.8")<A<2 and M4<13 and Ad<1 and all(d>R(".33") for d in p.width),"profile")
    strip=R("2.4")
    require((strip/2).cos()>R(1)/3,"strip")
    def trap(bound,h):
        return 2*bound/((2*R.pi()*strip/h).exp()-1)
    def tail(bound,g,limit):
        return 4*bound*(-(1-g)*limit).exp()/(1-g)
    x,y=R(".21"),R(".28")
    inner=trap(10**14,y)+tail(10**5,s,225*y)
    r=trap(10**23,x)+tail(10**19,0,400*x)
    h=trap(10**23,x)+tail(10**7,3*b,400*x)
    m=trap(10**23,x)+tail(10**5,b,400*x)
    print("quadrature errors",*(z.str(10) for z in (inner,r,h,m)))
    require(inner<R("4e-9") and r<R("2e-8") and h<R(".002") and m<R("2e-8"),"quadrature")
    require((2/R(".33"))**(2*s)*(x+1+1/(1-2*s))<100,"weighted moment")
    require(100*(9*32+R("1.1")*4*3*32)*R("4e-9")+113*R("2e-8")+R(".002")<R(".003"),"total quadrature")

def verify(v2,v1,d2,d1,o2,o1,h):
    norm=lambda z: ((abs(z).abs_upper().sqrt()+R("4e-8"))**2+R("2e-8")).sqrt()
    e = norm(v2)
    g = norm(d2)+2*e
    j = norm(o2)+4*g
    e1=(abs(v1).abs_upper()+R("4e-9")+M4.sqrt()*e)/A
    g1=(abs(d1).abs_upper()+R("4e-9")+M4.sqrt()*(g+2*e)+Ad*e1)/A
    j1=(abs(o1).abs_upper()+R("4e-9")+M4.sqrt()*(j+4*g)+2*Ad*g1)/A
    Z=(M4-A**2).sqrt()
    Zd=2*C*C*(1-u).sqrt()+2*Z
    Zo=4*Zd
    err=(C**3/q)*((j1+6*g1+3*e1)/q+4*(j+6*g+3*e)/a.sqrt()+3*e*(2*Z+e)
             +12*(g*(Z+e)+Zd*e)+2*g*(2*Zd+g)+2*(j*(Z+e)+Zo*e))
    H2=h+R(0,err+R(".003"))
    print("energy errors v,w,o",*(z.str(9) for z in (e,g,j)))
    print("endpoint errors",*(z.str(9) for z in (e1,g1,j1)))
    print("variational error",err.str(10))
    print("H_tt-2H_t lower",H2.lower().str(13),"upper",H2.upper().str(13))
    require(H2<R("-0.4"),"negative tail combination")
    sens=(R(".47")*u/b-b/u*H2.upper())/C**3
    print("S' lower at optimum",sens.lower().str(11))
    require(sens>R("1.12"),"sensitivity strictly increasing")
    require(R("125")*R(".0029")/2/R("1.1")**3>R(".13"),"cost gap")
    print("PASS S' > 1.12 at the optimal single switch in J")

if __name__=="__main__":
    constants()
    if "--saved" in sys.argv[1:]:
        data=Path(__file__).with_name("sums.txt").read_text("ascii")
        print(data.rstrip())
        values={line.split(" ",1)[0]:R(line.split(" ",1)[1]) for line in data.splitlines() if " [" in line}
        verify(*(values[k] for k in ("V2","V1","D2","D1","O2","O1","H")))
    else:
        verify(*run(write="--save" in sys.argv[1:]))
