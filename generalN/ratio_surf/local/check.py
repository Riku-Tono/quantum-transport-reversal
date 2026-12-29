"""Small independent direct sums at the centre of the certified rectangle."""
from shape import p,inner,require,R,Q
b=R(Q(229634852895,10**12))
s=2*b
a=1-s
q=1-b
u=R(Q(66619729175,10**11))
C=u**(-b)
A=C**2*(u/a+1-u)
width=(1-u,2*u-1,1-u)
rho=-2*C*C*(1-u)/A
O=R(0)

def trial(x,i,t,table,singular):
    c=table[i]
    v=c[0](t)
    for offset,y in ((1,t),(5,1-t)):
        for j,lam in enumerate((a,2*a-1,3*a-1,4*a-1)):
            v+=c[offset+j](y)*y**lam
    return v+(singular*x**(-s)/A if i==0 else O)

def f(x):
    return min(x,u)**(-b)

def G(d,end):
    cut=max(O,min(end,u-d))
    right=min(u,end)
    base=(cut*(cut+d))**q/q
    once=C*(2*(right**(2-b)-cut**(2-b))/(2-b)+d*(right**q-cut**q)/q)
    twice=C*C*(end-right)*(end+right+d)
    return base,once,twice

def direct(x,v,w,t,rule):
    Z=J=W=Zd=Jd=Wd=Zo=Jo=Wo=Ww=O
    for j,hw in enumerate(width):
        for l,r,wt in rule:
            for tp,jac in ((t+(1-t)*l,1-t),(t*r,t)):
                y=sum(width[:j])+hw*tp
                vy=trial(y,j,tp,p.coefs,1)
                wy=trial(y,j,tp,p.dc,rho)
                cy=trial(y,j,tp,p.oc,2*rho**2)
                scale=hw*jac*wt
                d=abs(x-y)
                count=int(d>u)
                Z+=scale*f(d)**2*vy
                Zd+=scale*f(d)**2*(wy+2*count*vy)
                Zo+=scale*f(d)**2*(cy+4*count*wy)
                term=scale*(y-x)*f(d)*f(y)
                h=count+int(y>u)+int(x>u)
                J+=term
                Jd+=term*h
                Jo+=term*h*(h-2)
                for k,(g1,g2) in enumerate(zip(G(d,1-max(x,y)),G(d,min(x,y)))):
                    m=k+count
                    item=scale*f(d)*(g1-g2)
                    W+=item*(v-vy)
                    Wd+=item*m*(v-vy)
                    Wo+=item*m*(m-2)*(v-vy)
                    Ww+=item*(w-wy)
    return Z,Zd,Zo,J,Jd,Jo,W,Wd,Wo,Ww

def main():
    rule=list(p.mesh(7,R(Q(1,2))))
    count=0
    for t,r,_ in p.mesh(5,R(Q(1,2))):
        front=inner(t,r,p.point(t,r),rule)
        back=inner(r,t,p.point(r,t),rule)
        for i,hw in enumerate(width):
            x=sum(width[:i])+hw*t
            v=trial(x,i,t,p.coefs,1)
            w=trial(x,i,t,p.dc,rho)
            for fw,bw,value in zip(front,back,direct(x,v,w,t,rule)):
                folded=fw[i]+bw[i+3]
                require(folded.overlaps(value) and abs(folded-value)<R("1e-4"),"direct sums")
                count+=1
    print("PASS",count,"direct midpoint sums and interval reflection bounds overlap")

if __name__=="__main__":
    main()
