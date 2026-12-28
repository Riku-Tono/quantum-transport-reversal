"""Independent direct triangular sums for both logarithmic variations.
Small quadrature grids check the reflection code, not the integration error.
"""
from shape import p, inner, R, Q, require, b, q, a, u, C, A, O

def trial(x,i,t,table,singular):
    c=table[i]
    v=c[0](t)
    for offset,y in ((1,t),(5,1-t)):
        for j,lam in enumerate((a,2*a-1,3*a-1,4*a-1)):
            v+=c[offset+j](y)*y**lam
    return v+(singular*x**(-2*b)/A if i==0 else O)

def f(x):
    return min(x,u)**(-b)

def G(d,end):
    cut=max(O,min(end,u-d))
    right=min(u,end)
    base=(cut*(cut+d))**q/q
    once=C*(2*(right**(2-b)-cut**(2-b))/(2-b)+d*(right**q-cut**q)/q)
    twice=C*C*(end-right)*(end+right+d)
    return base+once+twice,once+2*twice

def direct(x,v,t,rule):
    Z=J=W=Zd=Jd=Wd=O
    for j,w in enumerate(p.width):
        for l,r,wt in rule:
            for tp,jac in ((t+(1-t)*l,1-t),(t*r,t)):
                y=sum(p.width[:j])+w*tp
                vy=trial(y,j,tp,p.coefs,1)
                wy=trial(y,j,tp,p.dc,p.r0)
                scale=w*jac*wt
                d=abs(x-y)
                count=int(d>u)
                Z+=scale*f(d)**2*vy
                Zd+=scale*f(d)**2*(wy+2*count*vy)
                term=scale*(y-x)*f(d)*f(y)
                J+=term
                Jd+=term*(count+int(y>u))
                g1,h1=G(d,1-max(x,y))
                g2,h2=G(d,min(x,y))
                W+=scale*f(d)*(g1-g2)*(v-vy)
                Wd+=scale*f(d)*(h1-h2+count*(g1-g2))*(v-vy)
    return Z,Zd,J,Jd,W,Wd

def main():
    rule=list(p.mesh(7,R(Q(1,2))))
    count=0
    for t,r,_ in p.mesh(5,R(Q(1,2))):
        front=inner(t,r,p.point(t,r),rule)
        back=inner(r,t,p.point(r,t),rule)
        for i,w in enumerate(p.width):
            x=sum(p.width[:i])+w*t
            v=trial(x,i,t,p.coefs,1)
            for fw,bw,value in zip(front,back,direct(x,v,t,rule)):
                folded=fw[i]+bw[i+3]
                require(folded.overlaps(value) and abs(folded-value)<R("1e-40"),"direct sums")
                count+=1
    print("PASS",p.u0,count,"direct and folded rows agree")

if __name__=="__main__":
    main()
