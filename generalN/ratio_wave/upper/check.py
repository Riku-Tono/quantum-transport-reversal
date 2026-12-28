"""Recompute one-dimensional data and cross-check triangular row folding.
The full inner quadrature is carried out by quad.py.
"""
from quad import (mesh,point,inner,R,Q,b,a,C,A,u,width,zero,one,outer_step,
                  outer_n,data,s)
from verify import totals,require
q=1-b

def value(x,i,t,r):
    coefs=[R(Q(c,10**18)) for c in data[i]]
    def polynomial(coef,t):
        return sum(v*t**i for i,v in enumerate(coef))
    result=polynomial(coefs[:15],t)
    for offset,y in ((15,t),(43,r)):
        for j,lam in enumerate((a,2*a-1,3*a-1,4*a-1)):
            z=offset+7*j
            result+=polynomial(coefs[z:z+7],y)*y**lam
    if i==0:
        result+=x**(-s)/A
    return result

def F(x):
    return min(x,u)**(-b)

def G(d,p):
    left=max(zero,min(p,u-d))
    right=min(u,p)
    v=(left*(left+d))**q/q
    v+=C*(2*(right**(2-b)-left**(2-b))/(2-b)+d*(right**q-left**q)/q)
    v+=C*C*(p-right)*(p+right+d)
    return v

def direct(x,vx,t,rule):
    Z=J=W=zero
    for j,w in enumerate(width):
        for l,r,p in rule:
            for tp,jac in ((t+(1-t)*l,1-t),(t*r,t)):
                y=sum(width[:j])+w*tp
                vy=value(y,j,tp,1-tp)
                scale=w*jac*p
                d=abs(x-y)
                Z+=scale*F(d)**2*vy
                J+=scale*(y-x)*F(d)*F(y)
                W+=scale*F(d)*(G(d,1-max(x,y))-G(d,min(x,y)))*(vx-vy)
    return Z,J,W

def folding():
    rule=list(mesh(7,R(Q(1,2))))
    count=0
    for t,r,_ in mesh(5,R(Q(1,2))):
        front=inner(t,r,point(t,r),rule)
        back=inner(r,t,point(r,t),rule)
        for i,w in enumerate(width):
            x=sum(width[:i])+w*t
            for a1,b1,v in zip(front,back,direct(x,value(x,i,t,r),t,rule)):
                folded=a1[i]+b1[i+3]
                require(folded.overlaps(v) and abs(folded-v)<R("1e-45"),"triangular row")
                count+=1
    print("direct versus reflected rows:",count)

def outer():
    D2,b0,t0,E,W,i0,x0=totals()
    B=T=I=X2=zero
    zend=value(one,2,one,zero)
    count=0
    for t,r,wt in mesh(outer_n,outer_step):
        for i,w in enumerate(width):
            x=sum(width[:i])+w*t
            y=sum(width[i+1:])+w*r
            vx=value(x,i,t,r)
            tx=F(y)*G(y,x)
            B+=wt*w*C*F(x)*F(y)/2
            T+=wt*w*tx*(vx-zend)
            I+=wt*w*tx
            X2+=wt*w*x**(-2*s)
            count+=1
    for name,l,r in (("B",b0,B),("T",t0,T),("I",i0,I),("X2",x0,X2)):
        require(l.overlaps(r) and abs(l-r)<R("1e-32"),name)
    print("coefficient powers and G interval differences:",count,"outer points")
    print("PASS B, T, I, X2")

if __name__=="__main__":
    folding()
    outer()