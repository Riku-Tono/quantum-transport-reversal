"""Arb enclosures from the saved sums plus a signed finite-size transfer."""
import json,re
from target import base,previous,parts,profile,quad,R,Q
from dual import adjoint
import verify as old
from verify import show,require
z=profile()
def bound(M,B,g,h,n):
    return 2*M/((R("4.8")*R.pi()/h).exp()-1)+4*B/(1-g)*(-(1-g)*h*n).exp()
def check():
    require(quad.b0==Q(22963485289499074,10**17) and z.b0==Q(22963485289499073204934,10**23),"exponents")
    require(quad.u0==z.u0==Q(66619729175,10**11) and min(z.width)>R(".33"),"break")
    require(R("1.8")<z.A< R("1.91") and z.C<R("1.1") and z.M4<13,"profile")
    require(0<quad.b-z.b<R("8e-18") and quad.s<R(".46"),"exponent gap")
    for step in (z.outer_step,adjoint.approx_step):
        require((2/R(".33"))**(2*quad.s)*(step+1+1/(1-2*quad.s))<100,"weighted moment")
    vals=[
        ('inner',3*10**12,4000,quad.s,z.inner_step,z.inner_n,"5.6e-29"),
        ('D^2',2*10**21,5*10**19,0,z.outer_step,z.outer_n,"8.4e-33"),
        ('H',2*10**21,20000,3*quad.b,z.outer_step,z.outer_n,"4.6e-25"),
        ('I',2*10**21,8,quad.b,z.outer_step,z.outer_n,"8.4e-33"),
        ('lambda D',10**20,50000,quad.s,z.outer_step,z.outer_n,"4.2e-34"),
        ('adjoint inner',3*10**12,20000,quad.s,adjoint.sub_step,adjoint.sub_n,"2.3e-12"),
        ('adjoint norm squared',3*10**26,10**8,quad.s,adjoint.approx_step,adjoint.approx_n,"2.2e-17")]
    for label,M,B,g,h,n,cap in vals:
        val=bound(M,B,g,h,n)
        print("quadrature",label,val.str(10))
        require(val<R(cap),label)
    require(R("4.6e-25")+R("5.6e-29")*(100*(11+z.C*33)+26*200)+R("8.4e-33")*113+R("4.2e-34")<R("1.1e-24"),"H error")
    require(100+600*36+16*(138+2000)+200*12+4*3*138+1200*16+16*8*138+16*(68*3+12*135)+640+16*200+16*4*3+12+200*4==130856,"transfer constant")
    require(R("1.21")/R(".54")<3 and R("1.21")/(1-R(".46")*4/3)**R(".75")<3,"Lp")
    require(R(".46")*R("1.21")*4**R("1.46")<5,"slope")
    require(150000+4*16<151000,"clipped transfer")
    # Uniform comparison on J for H=0. For b in (.2296,.2297), 3b-1/2 > .1888.
    require(R(".84")/4*(1/R(".0816")-1)>R("2.36"),"leading")
    require(151000*R(2)**(-86*R(".1888"))<R("2.1"),"remainder")
    print("PASS shape, quadrature and transfer constants")
def totals():
    values=[R(0)]*8
    for k in range(parts):
        raw=json.loads((base/f"fine{k}.json").read_text("ascii"))
        require(raw["index"]==k and raw["parts"]==parts and raw["b"]==str(z.b0) and raw["u"]==str(z.u0),"target inputs")
        require(raw["nodes"]==sum(abs(j)%parts==k for j in range(-z.outer_n,z.outer_n+1)),"partial nodes")
        require(len(raw["values"])==8,"shape")
        values=[a+R(q) for a,q in zip(values,raw["values"])]
    for key,t in zip(("D2","B","T","E","W","I","X2","lambda D"),values):
        print(key,t.str(25))
    return values
def eta0():
    primary=old.totals()
    mass=primary[5]+R(0,R("6.7e-26"))
    rows=(base/"dual.txt").read_text("ascii").strip().splitlines()
    require(rows[0]==f"b {quad.b0} u {quad.u0}" and rows[1].startswith("I ") and rows[2].startswith("S "),"dual")
    require(R(rows[1][2:]).contains(mass),"I containment")
    y=R(rows[2][2:])
    print("dual square",y.str(20))
    approx=R("2.3e-12")*(1+3*quad.C+2)*15
    eta=((y.abs_upper().sqrt()+approx)**2+R("2.2e-17")).sqrt()
    eta+=abs(mass-quad.I0)/quad.A*(quad.M4.sqrt()+2/(1-2*quad.s).sqrt())
    eps=((primary[0].abs_upper().sqrt()+R("1.8e-23"))**2+R("6.7e-26")).sqrt()
    require(eps<R("2.6e-13"),"base residual")
    print("dual error at old exponent",eta.str(16))
    return eta,eps
def target():
    et0,ep0=eta0()
    d2,B,T,E,W,I,X2,Hcorr=totals()
    eps=((d2.abs_upper().sqrt()+R("5.6e-28"))**2+R("8.4e-33")).sqrt()
    eta=et0+20000*(quad.b-z.b)+16*(eps+ep0)
    approx=B+T+E-W-I*(1/(1-2*z.s)-X2)/z.A**2
    mass=I+R(0,R("8.4e-33"))
    corr=(z.endpoint()+R(0,R("5.6e-29")))*mass/z.A
    print("residual norm",eps.str(17))
    print("adjoint residual norm",eta.str(17))
    err=(eps/z.C2)*(eta+eps*z.C/z.q)
    print("variational error",err.str(17))
    interval=approx+corr-Hcorr+R(0,err+R("1.1e-24"))
    show("H",interval)
    return interval,mass
def slope():
    raw=(previous/"results.txt").read_text(encoding="utf-8-sig")
    pattern=r"\[([-0-9.e+]+) \+/- ([-0-9.e+]+)\]"
    m=re.search(r"^slope "+pattern+" "+pattern,raw,re.M)
    require(m is not None,"prior slope")
    d=R("142.134945",R(".000095"))
    require(R(m[1],R(m[2]))>d.lower() and R(m[3],R(m[4]))<d.upper(),"prior slope enclosure")
    return d
if __name__=="__main__":
    check()
    H,I=target()
    d=slope()
    root=z.b+H/d
    show("root at fixed break",root)
    gap=R("2.22e-23")
    show("minimum on J",root+R(-gap/2,gap/2))
