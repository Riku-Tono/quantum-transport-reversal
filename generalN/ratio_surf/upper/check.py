"""Check representative folded rows against direct quadrature and independent power sums."""
from quad import (mesh,point,adjoint,inner,R,Q,b,a,C,A,u,width,zero,one,outer_step,
                  outer_n,data,s,la,I0,J0)
from adjoint import inner as adjinner
from verify import totals,require
q=1-b

def polynomial(coef,t):
    return sum(v*t**i for i,v in enumerate(coef))
def value(x,i,t,r):
    coefs=[R(Q(c,10**18)) for c in data[i]]
    result=polynomial(coefs[:15],t)
    for offset,y in ((15,t),(43,r)):
        for j,lam in enumerate((a,2*a-1,3*a-1,4*a-1)):
            z=offset+7*j
            result+=polynomial(coefs[z:z+7],y)*y**lam
    if i==0:
        result+=x**(-s)/A
    return result
def multiplier(x,i,t,r):
    coefs=[R(Q(c,10**16)) for c in la[i]]
    result=polynomial(coefs[:13],t)
    for offset,y in ((13,t),(55,r)):
        for j,lam in enumerate((a,2*a-1,3*a-1,4*a-1,1-b,1-3*b,2-5*b)):
            z=offset+6*j
            result+=polynomial(coefs[z:z+6],y)*y**lam
    if i==0:
        result+=-2*I0*x**(-s)/A**2+2*J0*x**(-b)/A
    if i==2:
        result+=-I0*(1-x)**(-s)/A**2+J0*(1-x)**(-b)/A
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
    Z=J=W=K=zero
    for j,w in enumerate(width):
        for l,r,p in rule:
            for tp,jac in ((t+(1-t)*l,1-t),(t*r,t)):
                y=sum(width[:j])+w*tp
                vy=value(y,j,tp,1-tp)
                ly=multiplier(y,j,tp,1-tp)
                scale=w*jac*p
                d=abs(x-y)
                Z+=scale*F(d)**2*vy
                K+=scale*F(d)**2*ly
                J+=scale*(y-x)*F(d)*F(y)
                W+=scale*F(d)*(G(d,1-max(x,y))-G(d,min(x,y)))*(vx-vy)
    return Z,J,W,K
def folding():
    rule=list(mesh(7,R(Q(1,2))))
    count=0
    for t,r,_ in mesh(5,R(Q(1,2))):
        X=point(t,r)
        front=inner(t,r,X,rule)
        back=inner(r,t,point(r,t),rule)
        af=adjinner(t,r,X,rule)
        ab=adjinner(r,t,point(r,t),rule)
        lm=adjoint(t,r,X)
        for i,w in enumerate(width):
            x=sum(width[:i])+w*t
            v=direct(x,value(x,i,t,r),t,rule)
            for ind,(f,g,ref) in enumerate(((front,back,v[:3]),(af,ab,(v[3],v[1],v[2])))):
                for a1,b1,z in zip(f,g,ref):
                    val=a1[i]+b1[i+3]
                    require(val.overlaps(z) and abs(val-z)<R("1e-45"),("triangular row",ind))
                    count+=1
            require(abs(lm[i]-multiplier(x,i,t,r))<R("1e-45"),"multiplier")
            # The reflected J row enters the adjoint right hand side.
            jr=ab[1][2-i]+af[1][5-i]
            require(abs(jr-direct(1-x,value(1-x,2-i,r,t),r,rule)[1])<R("1e-45"),"reflected J")
    print("PASS 33 multipliers, 33 reflected J and",count,"folded row checks")
def outer():
    D2,b0,t0,E,W,i0,x0,Hcorr=totals()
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
    print("PASS B, T, I, X2 by power sums and piecewise primitives at",count,"outer points")
if __name__=="__main__":
    folding()
    outer()
