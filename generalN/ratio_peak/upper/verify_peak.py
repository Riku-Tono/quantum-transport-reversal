"""Arb verification of the local critical point and an explicit finite counterexample."""
import json
from tilt import (home, parts, p as z, require, R, Q, endpoint, Ad, r0)
from refined import p, residual
from certify import check as previous_check, totals, bound, slope, target
b,u,C,A,s,q=p.b,p.u,p.C,p.A,p.s,p.q
def interval(lo,hi):
    x,y=R(lo),R(hi)
    return (x+y)/2+R(0,(y-x)/2)
def report(label,x):
    print(label,x.lower().str(35),x.upper().str(35))
def check():
    previous_check()
    require(p.b0==z.b0 and p.u0==z.u0 and p.J0<1 and 1<p.I0<2,"profile")
    require(p.b0==Q(22963485289499073204934,10**23) and p.u0==Q(66619729175,10**11),"location")
    for step in (".13",".143",".15"):
        require((2/R(".33"))**R(".91853941157996296")*(R(step)+1+1/(1-2*s))<100,"moment")
    require(12*3**14+2<58*10**6,"complex tangent")
    require(3*2*3*58*10**6*19<2*10**10,"K tangent")
    require(3*500*58*10**6*12<11*10**11 and 9*11*10**11<5*10**13,"U tangent")
    require(9*3*58*10**6*11*10**11*13<10**23,"quadratic term")
    require(9*(3*10**10)**2<10**24 and 9*13*10**6*3*10**10*4<10**24,"tangent residual")
    ad=residual()
    tests=[
        ("adjoint inner",3*10**12,20000,s,ad.sub_step,ad.sub_n,"2.1e-13"),
        ("adjoint outer",3*10**26,10**8,0,ad.approx_step,ad.approx_n,"2.6e-24"),
        ("base inner",3*10**12,600,s,p.inner_step,p.inner_n,"1.2e-29"),
        ("base H",2*10**21,500,3*b,p.outer_step,p.outer_n,"1.2e-26"),
        ("pairing inner",3*10**12,600,s,R(".157"),890,"1.9e-29"),
        ("pairing outer",10**20,50000,s,R(".143"),940,"4.2e-26"),
        ("tilt inner",5*10**13,2000,s,R(".202"),475,"8.2e-19"),
        ("tilt square",10**24,10**21,0,R(".15"),1075,"4.4e-20"),
        ("tilt H",10**24,200000,3*b,R(".15"),1075,"4.3e-16"),
        ("tilt mass",10**24,200000,b,R(".15"),1075,"4.4e-20"),
        ("tilt pairing",10**24,200000,R(".45926970578998148"),R(".15"),1075,"4.4e-20")]
    for label,M,B,g,h,n,cut in tests:
        r=bound(M,B,g,h,n)
        print(label,r.str(13))
        require(r<R(cut),label)
    require(R("1.9e-29")*26*200+R("4.2e-26")<R("1.41e-25"),"pairing")
    require(R("1.2e-26")+R("1.2e-29")*100*(11+33*C)+113*R("8.4e-33")<R("7e-26"),"base")
    require(R("8.2e-19")*(100*(39+C*3*39)+26*200)+R("4.3e-16")+114*R("4.4e-20")<R("1.86e-14"),"tilt error")
    require(6*2*11*4<600 and 6*2*13*4*3<2000,"real inner")
    require((-R(".122")*1805).exp()<R("1e-90") and 150*R(".33")**(-3*b)+3000*R(".33")**(-s)*R("1e-90")**b<500,"base outer")
    require(4*30+3*4+2*26*38<2200 and 2200+9+3*5+2*260+1<3000,"real adjoint residual")
    require(2*C**3/q+R(".1")<5 and C*(2*C**2/q+2*C**2)+R(".2")<9,"real endpoint")
    print("PASS quadrature bounds")
def combine():
    values=[R(0)]*12
    for k in range(parts):
        row=json.loads((home/f"sum{k}.json").read_text("ascii"))
        require(row["index"]==k and row["parts"]==parts and row["b"]==str(z.b0) and row["u"]==str(z.u0),"tilt parameters")
        require(row["nodes"]==sum(abs(j)%parts==k for j in range(-1075,1076)) and len(row["values"])==12,"tilt size")
        values=[x+R(y) for x,y in zip(values,row["values"])]
    for k,v in zip(("D2","Bdot","Tdot","Edot","Wdot","mass","X2","lamDot","V2","linear","quadratic","I"),values):
        print(k,v.str(24))
    return values
def tilt():
    previous_H,imass=target()
    # Use the prior validated bounds for the original trial and the frozen multiplier.
    V1=z.endpoint()+R(0,R("5.6e-29"))
    D2,B,T,E,W,mass,X2,lamDot,V2,linear,quad,I=combine()
    require((I+R(0,R("4.4e-20"))).overlaps(imass),"mass overlap")
    plain=linear-quad-I*(1/(1-2*s)-X2)/A**2+imass*V1/A
    require(abs(plain-previous_H)<R("2e-14"),"base consistency")
    D1=endpoint()+R(0,R("8.2e-19"))
    norm=((D2.abs_upper().sqrt()+R("3e-17"))**2+R("4.4e-20")).sqrt()
    require(norm<R("2.2e-10"),"tangent residual")
    print("D1",D1.str(20),"norm",norm.str(14))
    h=B+T+E-W-mass*(1/(1-2*s)-X2)/A**2-lamDot
    # mass = dot I + 2 rho I. Endpoint correction derivative is
    # I D1/A + (dot I + rho I) V1/A.
    h+=(imass*D1+(mass+R(0,R("4.4e-20"))-r0*imass)*V1)/A
    c=R("1.09")
    e=R("1.775e-15")/c
    x=e/c
    y=R("3.05")*x/R("1.8")
    Et=(R("1.4")+R("1.18")*R("2.8")/c)/c
    require(Et<R("4.1"),"tangent energy")
    U=R(".94")
    lam=(R("6.5")+R("1.5")*R("3.05")/R("1.8")+2*U*R("2.81")*c+R("4.525e-8"))/c**2
    require(lam<13,"multiplier L2")
    err=2*(R("6.5")*x+R("1.5")*y)+2*U*e*(R("5.6")+e+Et)
    err+=13*R("1.18")*x+R("4.525e-8")*(norm+R("1.18")*x)/c**2
    err+=R("1.5")*(R("1.4")*x+Ad*y)/A
    print("tangent variational error",err.str(15))
    hu=-b/u*(h+R(0,err+R("1.86e-14")))
    report("H_u",hu)
    return hu
def corrected():
    d2,B,T,E,W,I,X2,_=totals()
    imass=I+R(0,R("8.4e-33"))
    values=(home/"residual.txt").read_text("ascii").strip().splitlines()
    head=f"b {p.b0} u {p.u0}"
    require(values[0]==head and values[1].startswith("I ") and values[2].startswith("S "),"dual labels")
    require(R(values[1][2:]).contains(imass),"integral")
    sq=R(values[2][2:])
    print("dual square",sq.str(20))
    approx=R("2.1e-13")*15*(1+3*C+2)
    eta=((sq.abs_upper().sqrt()+approx)**2+R("2.6e-24")).sqrt()
    eta+=abs(imass-p.I0)/A*(p.M4.sqrt()+2/(1-2*s).sqrt())
    eps=((d2.abs_upper().sqrt()+R("5.6e-28"))**2+R("8.4e-33")).sqrt()
    err=eps*(eta+eps*C/q)/p.C2
    print("residual caps",eps.str(15),eta.str(15),"variational error",err.str(15))
    require(eps<R("1.775e-15") and eta<R("2.1e-11"),"residual caps")
    vals=(home/"pairing.txt").read_text("ascii").strip().splitlines()
    require(vals[0]==head and vals[1].startswith("corr "),"pairing labels")
    pair=R(vals[1][5:])
    print("new pairing",pair.str(28))
    plain=B+T+E-W-I*(1/(1-2*s)-X2)/A**2
    corr=imass*(p.endpoint()+R(0,R("5.6e-29")))/A
    h=plain+corr-pair+R(0,err+R("2.11e-25"))
    report("H",h)
    report("beta(v)",b+h/slope())
    return h

def finish(hu,h):
    # The previous minimum and fixed-break bounds place b_* within 2e-23 of b.
    g=hu+R(0,3740*R("2e-23"))
    cur=interval(".951",".969")
    where=u-g/cur
    report("u*",where)
    require(R(".666197291756451")<where<R(".666197291756648"),"location")
    # H(b_*,v) is squeezed by the two parabolas at the minimum.
    loss=g*g/(2*cur)
    report("loss H(b_*,v)",loss)
    d=slope()
    root=b+(h-loss)/d
    report("beta(u*)",root)
    require(R(".22963485289499073204934399949")<root<R(".22963485289499073204934400884"),"root on J")
    v=R(".66619729175655")
    m=abs(v-where)
    require(m<R("1e-13"),"rational test point")
    excess=R(".969")*m.abs_upper()**2/2
    show=R(".2296348528949907320493440089")
    require(abs(show-b)<R("2e-23"),"slope range")
    fixed=h+(b-show)*d
    report("H at old v",fixed)
    g1=g+R(0,3740*R("4e-23"))
    direct=fixed+g1*(v-u)+cur*(v-u)**2/2
    fresh=fixed-loss+R(0,excess+3740*R("4e-23")*abs(v-u))
    require(fresh.overlaps(direct),"two routes to H")
    report("H at new break",fresh)
    require(R("1.8")<A<R("1.91") and C<R("1.1") and p.M4<13,"transfer profile")
    n=1150
    error=20*R(2)**(-n*(1-4*show))+151000*R(2)**(-n*(R(".5")-show))
    print("uniform transfer at n >= 2^"+str(n),error.str(15))
    report("finite at old v",fixed+R(0,error))
    report("finite at new break",fresh+R(0,error))
    report("loss at test break, b_*",excess)
    require(fixed-error>R("1.96e-23") and fresh+error<R("-3.76e-27"),"finite comparison")
    print("PASS explicit finite signs and upper bound")
if __name__=="__main__":
    check()
    hu=tilt()
    h=corrected()
    finish(hu,h)
