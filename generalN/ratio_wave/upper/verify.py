"""Combine three disjoint Arb sums, correct the endpoint and enclose the zero."""
from pathlib import Path
import json
import re
from quad import (b, b0, s, a, q, u, u0, width, C, C2, A, M4, R, Q, endpoint,
                  outer_n,outer_step,inner_step,inner_n)
folder=Path(__file__).resolve().parent

def require(p,label):
    if not p:
        raise ArithmeticError(label)

def constants():
    require(b0==Q(229634852894991,10**15) and u0==Q(6661973,10**7),"profile")
    require(C<R("1.1") and R("1.8")<A<2 and M4<13 and all(w>R(".33") for w in width),"shape")
    strip=R("2.4")
    require((strip/2).cos()>R(1)/3,"strip")
    def trap(bound,h):
        return 2*bound/((2*R.pi()*strip/h).exp()-1)
    def tail(bound,g,h,n):
        rate=1-g
        return 4*bound*(-rate*h*n).exp()/rate
    inside=trap(3*10**12,inner_step)+tail(4000,s,inner_step,inner_n)
    outside=trap(2*10**21,outer_step)
    r=outside+tail(5*10**19,0,outer_step,outer_n)
    h=outside+tail(20000,3*b,outer_step,outer_n)
    i=outside+tail(8,b,outer_step,outer_n)
    print("strip+tail inner, residual squared, H, I",*(z.str(10) for z in (inside,r,h,i)))
    require(inside<R("2e-20") and r<R("1.1e-33") and h<R("2.4e-17") and i<R("1.1e-33"),"tail")
    require((2/R(".33"))**(2*s)*(outer_step+1+1/(1-2*s))<100,"weighted moment")
    require(h+inside*100*(11+R("1.1")*33)+i*113<R("1.2e-16"),"H quadrature")

def totals():
    out=[R(0)]*7
    count=0
    for i in range(3):
        obj=json.loads((folder/f"part{i}.json").read_text("ascii"))
        require(obj["index"]==i and obj["parts"]==3 and obj["b"]==str(b0) and obj["u"]==str(u0),"inputs")
        require(obj["nodes"]==sum(abs(k)%3==i for k in range(-outer_n,outer_n+1)),"coverage")
        require(len(obj["values"])==7,"shape")
        count+=obj["nodes"]
        out=[x+R(y) for x,y in zip(out,obj["values"])]
    require(count==2*outer_n+1,"node count")
    print("nodes",count,2*inner_n+1)
    for name,x in zip(("D2","B","T","E","W","I","X2"),out):
        print(name,x.str(23))
    return out

def certify():
    d2,B,T,E,W,I,X2=totals()
    h=B+T+E-W-I*(1/(1-2*s)-X2)/A**2
    d1=endpoint()
    eps=((d2.abs_upper().sqrt()+R("2e-19"))**2+R("1.1e-33")).sqrt()
    mass=I+R(0,R("1.1e-33"))
    corr=(d1+R(0,R("2e-20")))*mass/A
    Z=(M4-A*A).sqrt()
    # ||v-z||_L <= eps/C, ||v-z||_2 <= eps/C^2.
    # |Q(y,z)| <= C/q ||y||_L ||z||_L.
    err=eps/C2*(4*C2*A.sqrt()/q+mass*Z/A+C/q*(2*Z+eps))
    interval=h+corr+R(0,err+R("1.2e-16"))
    for key,x in (("D1",d1),("trial",h),("endpoint correction",corr),
                  ("residual norm",eps),("variational error",err)):
        print(key,x.str(20))
    print("H lower",interval.lower().str(16),"upper",interval.upper().str(16))
    require(R("-6.747e-14")<interval<R("-8.311e-15"),"H interval")
    return interval,mass

def previous(mass):
    """Signed correction of the older trial at the same u."""
    old=R("0.229634852896")
    raw=(folder.parents[1]/"ratio_break/upper/results.txt").read_text(encoding="utf8")
    header=f"b = {Q(229634852896,10**12)} u = {u0} m = 2^ 1500"
    require(raw.count(header)==1,"old input")
    block=raw.split(header)[1].split("exit code")[0]
    def get(key):
        vals=re.findall("^"+key+r" (\[[^]]+\])$",block,re.M)
        require(len(vals)==1,"sample "+key)
        return R(vals[0])
    So=2*old
    qo=1-old
    Co=u**(-old)
    Ao=Co**2*(1-u+u/(1-So))
    Vo=(Co**4*(1-u+u/(1-2*So))-Ao**2).sqrt()
    Io=mass+R(0,32*(old-b))
    eps=((get("D2").abs_upper().sqrt()+R("4e-16"))**2+R("7e-28")).sqrt()
    corr=(get("D1")+R(0,R("4e-17")))*Io/Ao
    err=eps/Co**2*(4*Co**2*Ao.sqrt()/qo+Io*Vo/Ao+Co/qo*(2*Vo+eps))
    interval=get("H")+corr+R(0,err+R("4e-13"))
    print("previous H corrected lower",interval.lower().str(15),"upper",interval.upper().str(15))
    return old,interval

def enclose():
    current,mass=certify()
    old,first=previous(mass)
    deriv=(current-first)/(old-b)+R(0,R("2.8e-6"))
    require(deriv>129 and deriv<R("155.2"),"slope")
    print("-H_b lower",deriv.lower().str(14),"upper",deriv.upper().str(14))
    root=b+current/deriv
    print("continuous local zero",root.lower().str(23),root.upper().str(23))
    bl=R("0.22963485289499052")
    br=R("0.22963485289499095")
    require(old-R("2e-12")<bl<root<br<b<old,"root enclosure")
    limit=R("0.229634853628")
    transfer=427704*R(2)**(-2048*(R(1)/2-2*limit))
    print("transfer for m >= 2^2048",transfer.str(12))
    require(transfer<R("4e-20"),"transfer")
    for point,sign in ((bl,1),(br,-1)):
        interval=current+(b-point)*deriv+R(0,transfer)
        print("b",point.str(18),"finite lower",interval.lower().str(14),
              "upper",interval.upper().str(14))
        require(sign*interval>(R("3.08e-16") if sign==1 else R("1.15e-15")),"finite sign")
    # ratio_break/narrow.md (2) bounds the slopes beyond b0 and for u=2/3.
    require(first+R(0,transfer)<0,"negative to the right")
    require(R("1.05433e-7")-144*(limit-old)-transfer>0,"reference")
    print("PASS bracket and finite signs")

if __name__=="__main__":
    constants()
    print("b =",b0,"u =",u0)
    enclose()
