"""Compare the folded inner quadrature with a direct loop over both orientations."""
from clipped import (mesh, point, inner, R, Q, b, a, C, A, u, width, trial, coefs,
                     u0, zero, one)
q=1-b
def value(x,i,t):
    p=coefs[i]
    result=p[0](t)
    for offset,y in ((1,t),(5,1-t)):
        for j,lam in enumerate((a,2*a-1,3*a-1,4*a-1)):
            result+=p[offset+j](y)*y**lam
    if i==0:
        result+=x**(-2*b)/A
    return result

def F(x):
    return min(x,u)**(-b)

def G(d,p):
    # integrate 2r+d separately on each of the three ranges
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
                vy=value(y,j,tp)
                scale=w*jac*p
                d=abs(x-y)
                Z+=scale*F(d)**2*vy
                J+=scale*(y-x)*F(d)*F(y)
                W+=scale*F(d)*(G(d,1-max(x,y))-G(d,min(x,y)))*(vx-vy)
    return Z,J,W

def main():
    rule=list(mesh(7,R(Q(1,2))))
    count=0
    for t,r,_ in mesh(5,R(Q(1,2))):
        front=inner(t,r,point(t,r),rule)
        back=inner(r,t,point(r,t),rule)
        for i,w in enumerate(width):
            x=sum(width[:i])+w*t
            for a1,b1,v in zip(front,back,direct(x,value(x,i,t),t,rule)):
                folded=a1[i]+b1[i+3]
                if not folded.overlaps(v) or not abs(folded-v)<R("1e-45"):
                    raise ArithmeticError((u0,i,t,folded,v))
                count+=1
    print("u",u0,"direct and reflected rows agree:",count)

if __name__=="__main__":
    main()
