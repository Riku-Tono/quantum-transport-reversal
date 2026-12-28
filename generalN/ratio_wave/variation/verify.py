"""At u=.6661973 and its two nearby test points, enclose H_u and transfer it to the critical branch."""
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
    x,y=R(".145"),R(".24")
    inner=trap(10**12,y)+tail(10000,s,350*y)
    r=trap(10**19,x)+tail(10**18,0,840*x)
    h=trap(10**19,x)+tail(10**5,3*b,840*x)
    m=trap(10**19,x)+tail(10**5,b,840*x)
    print("quadrature bounds",*(z.str(10) for z in (inner,r,h,m)))
    require(inner<R("3e-15") and r<R("2e-26") and h<R("5e-11") and m<R("2e-26"),"tail or strip")
    require((2/R(".33"))**(2*s)*(x+1+1/(1-2*s))<100,"weighted moment")
    require(C<R("1.1") and R("1.8")<A<2 and M4<13 and Ad<1 and all(d>R(".33") for d in p.width),"profile")
    require(100*(36+R("1.1")*3*36)*R("3e-15")+113*R("2e-26")+R("5e-11")<R("1e-10"),"total quadrature")

def verify(v2,v1,d2,d1,h,base=None):
    norm=lambda z: ((abs(z).abs_upper().sqrt()+R("3e-14"))**2+R("2e-26")).sqrt()
    e = norm(v2)
    g = norm(d2)+2*e
    e1=(abs(v1).abs_upper()+R("3e-15")+M4.sqrt()*e)/A
    g1=(abs(d1).abs_upper()+R("3e-15")+M4.sqrt()*(g+2*e)+Ad*e1)/A
    Z=(M4-A**2).sqrt()
    Zd=2*C*C*(1-u).sqrt()+2*Z
    err=(C**3/q)*((g1+3*e1)/q+4*(g+3*e)/a.sqrt()+3*e*(2*Z+e)+2*(g*(Z+e)+Zd*e))
    Ht=h+R(0,err+R("1e-10"))
    Hu=-(b/u)*Ht
    print("norm errors v, w and endpoint errors",*(z.str(9) for z in (e,g,e1,g1)))
    print("variational error",err.str(9))
    for key,val in (("H_t",Ht),("H_u",Hu)):
        print(key,"lower",val.lower().str(13),"upper",val.upper().str(13))
    if p.side:
        require(p.b0==Q(229634852894985,10**15),"exponent")
        require(p.u0=={"left":Q(6661972915,10**10),"right":Q(666197292,10**9)}[p.name],"u")
        # A consistency check at bd. This extra H enclosure is not used to transfer H_u.
        err0=(C**3/q)*(e1/q+4*e/a.sqrt()+e*(2*Z+e))
        plain=base+R(0,err0+R("1e-10"))
        print("H at bd, lower",plain.lower().str(11),"upper",plain.upper().str(11))
        # From convexity.py and the new upper/ certificate.
        moved=Hu+R(0,R("1.43e-10"))
        print("H_u at beta, lower",moved.lower().str(11),"upper",moved.upper().str(11))
        require(moved<0 if p.name=="left" else moved>0,"derivative sign")
        print("PASS",p.name,"derivative")
        return
    # Confirm previous root bracket, mixed-derivative and b-derivative estimates.
    require(p.u0==Q(6661973,10**7) and p.b0==Q(229634852894985,10**15),"point")
    d=Q(115,10**15)
    require(p.b0-d==Q(22963485289487,10**14) and p.b0+d==Q(2296348528951,10**13),"zero bracket")
    require(R("7.7e-9")<Hu<R("8.1e-9"),"H_u enclosure")
    lo=(R("7.7e-9")-24000*R(d))/R("155.2")
    hi=(R("8.1e-9")+24000*R(d))/129
    require(lo>R("3.18e-11") and hi<R("8.42e-11"),"branch sign")
    print("b'(0.6661973) bounds from earlier bracket",lo.str(12),hi.str(12))
    print("PASS positive derivative at the root")

if __name__=="__main__":
    constants()
    if "--saved" in sys.argv[1:]:
        data=Path(__file__).with_name((p.name+"_" if p.side else "")+"sums.txt").read_text("ascii")
        print(data.rstrip())
        require(data.splitlines()[0]==f"b = {p.b0} u = {p.u0}","file label")
        values={line.split(" ",1)[0]:R(line.split(" ",1)[1]) for line in data.splitlines() if " [" in line}
        verify(*(values[k] for k in ("V2","V1","D2","D1","H'")),base=values.get("H"))
    else:
        verify(*run())
