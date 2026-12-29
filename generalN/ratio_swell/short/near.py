"""Quantitative .229 profile test. Constants refer to the actual critical branch."""
import sys,csv
from pathlib import Path
base=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(base.parent/".codex_math_dependencies"))
from flint import arb as R,ctx
ctx.prec=120

def need(t,v):
    if not t:raise ArithmeticError(v)

def check():
    n=8192
    a=[0]*n
    with (base/"ratio_crest/sensitivity/density.csv").open("r",encoding="ascii",newline="") as f:
        for row in csv.DictReader(f):a[int(row["cell"])]=int(row["lower"])
    p=0;total=R(0)
    for i in range(5456,1,-1):
        # Lower integral over any part of cell i, then the whole logarithmic width.
        lb=(R(min(p,p+a[i]))/(n*2**18)-R(".00003"))/R("1.324")
        if lb>0:total+=lb*2/(2*i+1)
        p+=a[i]
        if i==17:
            print("left logarithmic integral from 17/8192 exceeds",total.lower())
            need(total>23,"outer area")
    print("left logarithmic integral exceeds",total.lower())
    need(total>34 and total+R(16).log()*R("3.6")>44,"anchor area")
    d=R(".025")
    def gain(x):return ((R(x)*d).exp()-1)/d
    X,Y,p,V,A,C,I=map(R,("1.71","1.96","2.92","2.48","1.57",".532",".832"))
    u=R(".6661972917565505").union(R(".666197291756552")).union(R(".666197291756549"))
    b=R(".22963485289499073").union(R(".22963485289499074"))
    s=2*b
    mass=1+s*u/(1-s)
    fourth=1+2*s*u/(1-2*s)
    row=2*u**s*R(".5")**(1-s)/(1-s)
    need(mass<A and fourth<p**2 and fourth-mass**2<V**2 and row<R("2.2"),"moments")
    need(R("1.0989514")*u**(3*b)<I and I/mass<C,"I and C")
    E,J=(V*X).sqrt(),Y*R("2.2").sqrt()
    direct=(2*R(".82")*E*X*R("1.125")*(R("1.5")*d).exp()
            +(p*Y+E*J+2*I)*d.exp()/2+2*I*gain(1)*gain("2.5"))
    D=gain(1)*(p+E)
    adj=gain("1.5")*(R("1.45")+3*R("1.05")+2*R(".82")*X)+C*p*gain("3.5")+J*gain(1)
    err=direct+d.exp()*D*adj+(R("3.5")*d).exp()*R(".86")*D**2
    print("remainder/d^2 <",err.upper())
    need(err<145,"remainder")
    for den,area,t in [(65536,44,".0069"),(4096,34,".007"),(500,23,".0061")]:
        add=(b-R(".229"))*(u*den).log()
        e=R(t)+add
        need(e<R(".025") and (u*den)**b*(-e).exp()>R("3.75"),"endpoint")
        z=(-R("1.5")*e).exp()*(area*(b-R(".229"))-145*e**2)
        print(den,t,"distance to the critical shape",e.upper(),"floor",z.lower())
        need(z>R(".0005"),"new radius")
    print("PASS")
if __name__=="__main__":check()
