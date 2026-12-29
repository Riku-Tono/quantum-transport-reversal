"""Sharpen the branch bracket using a second enclosure at b + 5e-11."""
from verify import (R,Q,b,u,require,show,constants,totals,formula,aux_residual,folder)
from shifted import moved
import json
def shifted_totals(z):
    values=[R(0)]*8
    for k in range(2):
        raw=json.loads((folder/f"offset{k}.json").read_text("ascii"))
        require(raw["index"]==k and raw["parts"]==2 and raw["b"]==str(z.b0) and raw["u"]==str(z.u0),"offset inputs")
        require(raw["nodes"]==sum(abs(j)%2==k for j in range(-z.outer_n,z.outer_n+1)),"partial nodes")
        require(len(raw["values"])==8,"shape")
        values=[a+R(q) for a,q in zip(values,raw["values"])]
    for key,t in zip(("D2","B","T","E","W","I","X2","lambda D"),values):
        print("offset",key,t.str(18))
    return values
def error_caps(z):
    print("offset target",z.b0)
    require(z.b<R(".23") and z.C<R("1.1") and R("1.8")<z.A<2 and z.M4<13,"profile")
    require((2/R(".33"))**(2*z.s)*(z.outer_step+1+1/(1-2*z.s))<100,"moment")
    def bound(M,B,g,h,n):
        return 2*M/((R("4.8")*R.pi()/h).exp()-1)+4*B/(1-g)*(-(1-g)*h*n).exp()
    vals=[
        ('inner',3*10**12,4000,z.s,z.inner_step,z.inner_n,"1.3e-20"),
        ('D^2',2*10**21,5*10**19,0,z.outer_step,z.outer_n,"2.6e-20"),
        ('H',2*10**21,20000,3*z.b,z.outer_step,z.outer_n,"9e-18"),
        ('I',2*10**21,8,z.b,z.outer_step,z.outer_n,"2.6e-20"),
        ('lambda D',10**20,50000,z.s,z.outer_step,z.outer_n,"1.4e-21")]
    for label,M,B,g,h,n,cap in vals:
        val=bound(M,B,g,h,n)
        print("offset quadrature",label,val.str(10))
        require(val<R(cap),label)
    require(R("9e-18")+R("1.3e-20")*100*(11+z.C*33)+R("2.6e-20")*113<R("7.5e-17"),"H error")
    require(R("1.4e-21")+R("1.3e-20")*26*200<R("7e-17"),"pair error")
    # Constants in the perturbation estimate.
    a,q,r,C=map(R,(".54",".77",".08","1.1"))
    require(2*C**2*((2/r**3).sqrt()+1/(2*r.sqrt()))<156,"P'")
    require(8*C**2*(1/a**2+1/(2*a))<43,"L'")
    require(156+43*4<330,"z'")
    require(C*((2/a**3).sqrt()+1/(2*a.sqrt()))<5,"F'")
    require(4*C**2*(1/q**2+1/(2*q))<12,"G'")
    require(2*5+12*R(2).sqrt()<27 and 4*(2*5+12*C/q)<110,"T', U'")
    require(C*(5+C/q)<8 and 2*5+8*R(2).sqrt()<22,"e'")
    require(2*C**2*(1/a**2+1/(2*a))<11 and C**2*R(2).sqrt()/q<R("2.3"),"A', I")
    require(4*(27/R("1.8")+R("2.3")*11/R("1.8")**2)+R("2.3")*156/R("1.8")<300,"endpoint")
    require(2*C**3*R(2)**R(".23")/q**2<8 and 43*130+27+3*22+2*110*4+2*8*330+300+220<20000,"total")
def shifted(z,eps0,eta0):
    require(eps0<1,"primary residual")
    d2,B,T,E,W,I,X2,Hcorr=shifted_totals(z)
    eps=((d2.abs_upper().sqrt()+R("1.3e-19"))**2+R("2.6e-20")).sqrt()
    eta=eta0+20000*R("5e-11")+16*(eps+eps0)
    h=B+T+E-W-I*(1/(1-2*z.s)-X2)/z.A**2
    corr=(z.endpoint()+R(0,R("1.3e-20")))*(I+R(0,R("2.6e-20")))/z.A
    print("offset residual norm",eps.str(16))
    print("offset adjoint residual norm",eta.str(16))
    err=(eps/z.C2)*(eta+eps*z.C/z.q)
    print("offset variational error",err.str(16))
    interval=h+corr-Hcorr+R(0,err+R("1.45e-16"))
    show("offset H interval",interval)
    return interval
def refine():
    constants()
    main=totals()
    base=formula(*main)
    eps0=((main[0].abs_upper().sqrt()+R("1.8e-23"))**2+R("6.7e-26")).sqrt()
    eta0=aux_residual(main[5]+R(0,R("6.7e-26")))
    z=moved()
    error_caps(z)
    alt=shifted(z,eps0,eta0)
    old=R("0.229634852896")
    dt=R("5e-11")
    require(old-R("2e-12")<b<old and z.b-old<R("5e-11"),"branch")
    slope=(base-alt)/dt+R(0,1400000*R("5.2e-11"))
    show("slope",slope)
    require(slope>125,"decreasing")
    mid=b+base/slope
    show("root",mid)
    require(old-R("2e-12")<mid<old,"root range")
    # location.py uses the independent first.txt enclosure to narrow u_*.
    gap=R("6.75e-23")
    show("minimum on J",mid+R(-gap/2,gap/2))
    transfer=427704*R(2)**(-2304*(R(1)/2-2*old))
    print("transfer at 2^2304",transfer.str(13))
    require(R("142.13485")<slope<R("142.13504"),"slope rounding")
    lo=R(".22963485289499073204868")
    hi=R(".22963485289499073204994")
    require(lo<mid-gap and mid<hi,"rounded enclosure")
    for k,x,sign,margin in ((2304,lo,1,R("9e-21")),(2304,hi,-1,R("3.8e-23")),
                            (2048,R(".22963485289499073205018"),-1,R("8e-22"))):
        error=427704*R(2)**(-k*(R(1)/2-2*old))
        p=base+(b-x)*slope+R(0,error)
        show(f"finite lower and upper at b={x.str(24)} m>=2^{k}",p)
        require(sign*p>margin,"finite inequality")
    print("PASS branch and finite signs")
    return mid,base,slope,gap,transfer
if __name__=="__main__":
    refine()
