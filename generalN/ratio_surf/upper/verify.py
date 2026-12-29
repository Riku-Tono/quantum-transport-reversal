"""Residual correction and transfer to finite sizes for u = .66619729175."""
import json
from pathlib import Path
from quad import (R,Q,b,u,C,C2,A,M4,I0,J0,s,a,q,width,b0,u0,
                  outer_step,outer_n,inner_step,inner_n,endpoint)
from adjoint import approx_step,approx_n,sub_step,sub_n
folder=Path(__file__).resolve().parent
def require(p,label):
    if not p:raise ArithmeticError(label)
def show(label,x):
    print(label,x.lower().str(28),x.upper().str(28))
def constants():
    require((b0,u0)==(Q(22963485289499074,10**17),Q(66619729175,10**11)),"location")
    require(C<R("1.1") and J0<1 and 1<I0<2 and R("1.8")<A<2 and M4<13 and all(t>R(".33") for t in width),"shape")
    strip=R("2.4")
    require((strip/2).cos()>R(1)/3,"strip")
    def bound(M,B,g,h,n):
        return 2*M/((2*R.pi()*strip/h).exp()-1)+4*B/(1-g)*(-(1-g)*h*n).exp()
    for step in (outer_step,approx_step):
        require((2/R(".33"))**(2*s)*(step+1+1/(1-2*s))<100,"weighted moment")
    vals=[
        ('inner',3*10**12,4000,s,inner_step,inner_n,"1.8e-24"),
        ('D^2',2*10**21,5*10**19,0,outer_step,outer_n,"6.7e-26"),
        ('H',2*10**21,20000,3*b,outer_step,outer_n,"1.7e-21"),
        ('I',2*10**21,8,b,outer_step,outer_n,"6.7e-26"),
        ('lambda D',10**20,50000,s,outer_step,outer_n,"4e-27"),
        ('adjoint inner',3*10**12,20000,s,sub_step,sub_n,"1.7e-9"),
        ('adjoint norm squared',3*10**26,10**8,s,approx_step,approx_n,"4.1e-14")]
    for label,M,B,g,h,n,cap in vals:
        val=bound(M,B,g,h,n)
        print("quadrature",label,val.str(10))
        require(val<R(cap),label)
    require(9*26*R(10**24)<3*10**26,"adjoint strip")
    require(9*R("1.3e7")*R("7e9")*4<10**20,"pair strip")
    require(23*3**12+20<13000000 and 9*3*2*13000000*38<3*10**12,"lambda strip")
    require(3*26*2*38*9<200000 and R(".33")**(-s)*26*750<50000,"real axis")
    require(R("1.7e-21")+R("1.8e-24")*100*(11+C*33)+R("6.7e-26")*113<R("1.1e-20"),"H error")
    require(R("4e-27")+R("1.8e-24")*26*R("200")<R("1e-20"),"pair error")
def totals():
    values=[R(0)]*8
    count=0
    for k in range(2):
        raw=json.loads((folder/f"part{k}.json").read_text("ascii"))
        require(raw["index"]==k and raw["parts"]==2 and raw["b"]==str(b0) and raw["u"]==str(u0),"inputs")
        require(raw["nodes"]==sum(abs(j)%2==k for j in range(-outer_n,outer_n+1)),"partial nodes")
        require(len(raw["values"])==8,"shape")
        values=[a+R(b) for a,b in zip(values,raw["values"])]
        count+=raw["nodes"]
    require(count==2*outer_n+1,"count")
    print("nodes",count,2*inner_n+1)
    for key,z in zip(("D2","B","T","E","W","I","X2","lambda D"),values):
        print(key,z.str(24))
    return values
def aux_residual(mass):
    rows=(folder/"residual.txt").read_text("ascii").strip().splitlines()
    require(rows[0]==f"b {b0} u {u0}" and rows[1].startswith("I ") and rows[2].startswith("S "),"residual input")
    require(R(rows[1][2:]).contains(mass),"I containment")
    y=R(rows[2][2:])
    print("adjoint square sum",y.str(18))
    approx=R("1.7e-9")*(1+3*C+2)*15
    eta=((y.abs_upper().sqrt()+approx)**2+R("4.1e-14")).sqrt()
    eta+=abs(mass-I0)/A*(M4.sqrt()+2/(1-2*s).sqrt())
    return eta
def formula(d2,B,T,E,W,I,X2,Hcorr):
    D1=endpoint()
    mass=I+R(0,R("6.7e-26"))
    eps=((d2.abs_upper().sqrt()+R("1.8e-23"))**2+R("6.7e-26")).sqrt()
    h=B+T+E-W-I*(1/(1-2*s)-X2)/A**2
    corr=(D1+R(0,R("1.8e-24")))*mass/A
    print("trial",h.str(19))
    print("endpoint correction",corr.str(19))
    print("residual norm",eps.str(16))
    print("corrected midpoint arithmetic",(h+corr-Hcorr).str(24))
    eta=aux_residual(mass)
    print("adjoint residual norm",eta.str(16))
    err=(eps/C2)*(eta+eps*C/q)
    print("variational error",err.str(16))
    interval=h+corr-Hcorr+R(0,err+R("2.1e-20"))
    show("H interval",interval)
    return interval
def enclose(interval):
    # ratio_wave/upper and ratio_break/variation/branch
    require(R("-1.13015e-15")<interval<R("-1.12998e-15"),"main H interval")
    old=R("0.229634852896")
    du=abs(u-R(".6661973"))
    require(R("141.1988")-24000*du>R("141.198") and R("143.0736")+24000*du<R("143.074"),"slope")
    slope=R("142.136",R(".938"))
    root=b+interval/slope
    require(old-R("2e-12")<root<old,"root")
    require(R(".22963485289499073199599")<root<R(".22963485289499073210212"),"first enclosure")
    show("continuous branch at u",root)
    gap=R(".006")*R("2.5e-10")**2
    show("continuous minimum on J",root+R(-gap/2,gap/2))
    mt=2304
    transfer=427704*R(2)**(-mt*(R(1)/2-2*old))
    print("finite error for 2^",mt,transfer.str(14))
    require(transfer<R("2.41e-23"),"transfer")
    print("PASS primary enclosure and transfer")
if __name__=="__main__":
    constants()
    enclose(formula(*totals()))
