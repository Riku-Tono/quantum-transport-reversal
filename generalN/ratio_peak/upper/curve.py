"""Uniform curvature on J, plus an extended range of strict derivative signs."""
from verify_peak import R, Q, require, report, interval, u as v, home
from math import prod
import re
def analytic():
    a=R(".2412")
    h=2*a
    c=R(".121")
    s=R(".46")
    require(1-R(".66688")>R(".3318") and 2*R(".66591")-1>R(".3318"),"width")
    # All centers in [.66591,.66688].
    require(R(".08")/R(".3318")<a and R(".08")/R(".66591")<c,"radii")
    require((1-h)**R("1.55")>R(".35"),"central coercivity")
    require((1-a)**2*(1+h)**(-s)*(2*a.asin()+s*h.asin()).cos()>R(".35"),"outer coercivity")
    mix=h-R(".08")/R(".3341")+h*a
    require(mix<R(".361") and (1-mix)*(1+h)**(-s)*(mix.asin()+s*h.asin()).cos()>R(".35"),"mixed")
    require((1-h)**(-s/2)<R("1.17") and (1-c)**(-s/2)<R("1.031"),"F")
    require(R(".66688")**(-R(".459"))>R("1.09")**2 and R(".66591")**(-s)<R("1.21"),"C")
    require(R("1.21")*(1+R(".66688")*s/(1-s))<R("1.91"),"A")
    require(R("1.09")**2*(1+R(".66591")*R(".459")/R(".541"))>R("1.8"),"A")
    require(R(".08")*s/(1-s+s*R(".66591"))<R(".044"),"A ratio")
    require(R("1.91")*R("1.044")*(1-c)**(-s)<R("2.12") and R("1.8")*R(".956")*(1+c)**(-s)>R("1.62"),"complex A")
    require((1+a)**R(".55")<R("1.13") and (1+h)*(1-a)**(-s)<R("1.7") and (1+a)*(1-c)**(-s)<R("1.33"),"jP")
    require(R(".3341")**R(".0814")/R(".0814")<R("11.4") and R(".3341")*R(".3318")**(-2*s)<1 and R(".3341")*R("1.21")**2<R(".49"),"P2")
    require(R("11.4")*R("1.13")**2+R("1.7")**2+R(".49")*R("1.33")**2<R("4.3")**2,"jP norm")
    require(R(".3341")*6*a*a<R(".343")**2,"j")
    E=(R("4.3")+R(".343")*R("2.12"))/(R("1.09")*R(".35"))
    require(E<R("13.3") and E/R("1.09")<R("12.2"),"energy")
    require((R("1.21")*R("1.031")**2+R("2.12")+R("4.3")*R("12.2"))/R("1.62")<35,"endpoint")
    J=R("1.49")
    F=R("1.17")
    require(J**2*R("1.031")**2<R("2.4"),"G")
    require(2*J**2*F*R("2.4")*R(".94")<12,"W")
    require(2*J*F**3<5 and (J*F)**3*R("6.5")<35 and J*F*R("2.4")*R("1.5")<R("6.3"),"B,T,E")
    require(5+35*R("12.2")+R("6.3")*35+12*R("13.3")**2<3000,"H")
    print("PASS analytic radius 0.08 and bound 3000")
def anchor():
    text=(home.parents[1]/"ratio_break"/"variation"/"verification.txt").read_text("utf-8-sig")
    pat=r"\[([-+0-9.e]+) \+/- ([-+0-9.e]+)\]"
    raw=re.findall("H_u lower "+pat+" upper "+pat,text)
    require(len(raw)==3,"source nodes")
    tab=[]
    for j,(x,y,z,w) in enumerate(raw):
        a=R(x,R(y))
        b=R(z,R(w))
        shift=R("1.01e-12")*(3740 if j<2 else 24000)
        tab.append(interval(a,b)*10**6+R(0,shift*10**6))
    tab.insert(1,R(0,R(".00008")))
    return tab
nodes=[R(".66619"),v,R(".66620"),R(2)/3]
nodes=[(x-v)*10**6 for x in nodes]
def basis(data):
    # Interpolate g minus the fixed line 0.96 t in micro-units.
    slope=R(".96")
    weights=[(y-slope*x)/prod(x-z for j,z in enumerate(nodes) if i!=j) for i,(x,y) in enumerate(zip(nodes,data))]
    def estimate(t,derivative):
        d=[t-x for x in nodes]
        w=prod(d)
        def coeff(i):
            return prod(x for j,x in enumerate(d) if i!=j)
        def coeffprime(i):
            return sum(prod(x for j,x in enumerate(d) if j not in (i,k)) for k in range(4) if i!=k)
        D=R(".08")
        if derivative:
            dw=sum(coeff(i) for i in range(4))
            error=3000*(5*abs(dw)*R("1e-18")/D**5+6*abs(w)*R("1e-24")/D**6)
            return slope+sum(y*coeffprime(i) for i,y in enumerate(weights))+R(0,error)
        error=3000*5*abs(w)*R("1e-18")/D**5
        return slope+sum(y*coeff(i) for i,y in enumerate(weights))/t+R(0,error/abs(t))
    return estimate
def scan(a,b,n,der=True):
    step=(R(b)-R(a))/n
    fun=basis(anchor())
    vals=[fun(R(a)+step*R(Q(2*i+1,2))+R(0,step/2),der) for i in range(n)]
    result=interval(min(x.lower() for x in vals),max(x.upper() for x in vals))
    print("curvature" if der else "slope from v",a,b,n,result.lower().str(12),result.upper().str(12))
    return result
def main():
    analytic()
    require(R(".902")<scan("-18.29175","18.70825",1000)<R("1.017"),"J")
    require(R(".951")<scan("-.0001",".0001",1)<R(".969"),"center")
    require(R(".04")<scan("-287.29175","-18",1500,False)<2,"left")
    require(R(".04")<scan("18","682.70825",3000,False)<2,"right")
if __name__=="__main__":
    main()
