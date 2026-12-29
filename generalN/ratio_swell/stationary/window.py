"""Rational interval check for the first pure-power segment. No external data."""
from fractions import Fraction as Q

def require(ok,*msg):
    if not ok: raise ArithmeticError(msg)

def power_lower(x):
    # Lower multiple of 10^-6 for x^(54/23), 0 <= x <= 1.
    T=10**6
    left,right=0,T+1
    target=x.numerator**54*T**23
    scale=x.denominator**54
    while left+1<right:
        mid=(left+right)//2
        if mid**23*scale<=target:left=mid
        else:right=mid
    return Q(left,T)

def check(den,beta,t,g,loss,adj,top=1000):
    beta,t,g,loss,adj=map(Q,(beta,t,g,loss,adj))
    r=Q(1,den)
    def u(v):return Q(v)
    require(r<=Q(1,750) and beta>=u(".2284") and beta<u(".23"))
    require(r**54<(t*u(".54"))**100 and r**77<g**100)
    require(u("4.4")*g+u("3.4")*r<loss and 139**2*r<=adj**2)
    gamma=1/(1-4*beta)-1/u(".54")
    require(gamma>(1+u(".852")+t)**2/u(".54"))
    require(u(".525")*(1+t)<2*(u(".5")-loss))
    if top<1000:
        require(den<1024 and Q(top,1000)**1000*u(".54")**500*den**229 > 1)
    maximum=None
    for i in range(top):
        x,X=Q(i,1000),Q(i+1,1000)
        p=min(t,r/(u(".54")*x*x)) if i else t
        k=min(u(".852"),Q(23,27)*(1-power_lower(x))+p)
        # Only the stationary test uses V4. No such hypothesis for the last row.
        if i>=475:
            require(top==1000)
            cost=u(".35")-max(0,1/(x*x)-4)**2
            require(cost>0)
            k=min(k,u(".852")*u("12.5")*r/(x**4*cost))
        D=1+k+p
        I=u(".5")+u(".525")*k
        J=min(u(".65"),(1+k)/2)
        val=(-4*(I-loss)*gamma/D**2+6*J*X/u(".31")
             +(u(".16")+u("3.65")*k)*X**3/u(".77")
             +X**2*(4*I+u("4.72")*(p+k*(1-1/D)))/u(".54")+adj)
        if maximum is None or val>maximum:maximum,where=val,i
    require(maximum<-Q(1,10),den,where,maximum)
    print("den",den,"b >=",beta,"X intervals",top,"max upper rounded up / 10^6",
          -((-maximum*10**6)//1),"cell",where)

def main():
    r=Q(1,750)
    g=Q(".0062")
    require((1-r)**23*Q("1.001")**100>1)
    require(r**77<g**100 and r**31<Q(".129")**100)
    require(2*Q(".129")/Q(".31")+Q("1.01")*Q(".852")*g/Q(".77")<1)
    require(2/Q(".77")**2+(2*r/Q(".54")+1/Q("1.54"))/Q(".77")<Q("4.4"))
    require(Q("1.3")/(1-r)+Q("1.3")*(1+r+2*g)<Q("2.63"))
    require(2/(1-r)<Q("2.01") and Q("1.3")*Q("2.01")**2<Q("5.3"))
    require((1+r+2*g)*Q("6.25")/Q(".77")<Q("8.3"))
    require(Q(".001")+Q("9.3")*g+(Q("26.6")+Q("5.3"))*r<Q(".16"))
    check(2400,".2284",".0277",".0025",".013","2.84")
    check(2048,".229",".0302",".00283",".015","3.08")
    check(1600,".2296",".0345",".00342",".018","3.48")
    check(750,".2284",".052",".0062",".032","5.08",299)
    print("PASS stationary prefixes and pure-power replacement")
if __name__=="__main__":main()
