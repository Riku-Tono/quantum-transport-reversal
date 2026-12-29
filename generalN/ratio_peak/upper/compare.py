"""Check optimized rows against direct sums and independent piecewise primitives."""
from verify_peak import R,Q,p,z,require,home,combine
import tilt, pairing, json
from refined import residual
import check as reference
def independent():
    for key in ("b","s","a","q","C","A","u","width","I0","J0","point","adjoint","inner"):
        setattr(reference,key,getattr(p,key))
    reference.la=json.loads((home/"dual.json").read_text("ascii"))
    reference.adjinner=residual().inner
    reference.folding()
    nodes=list(pairing.rule())[850:931:5]
    rule=[a[:3] for a in nodes]
    count=0
    for t,r,_ in p.mesh(5,R(".4")):
        x1=pairing.inner(t,r,nodes)
        x2=pairing.inner(r,t,nodes)
        s1=tilt.inner(t,r,tilt.point(t,r),rule)
        s2=tilt.inner(r,t,tilt.point(r,t),rule)
        for i,w in enumerate(p.width):
            x=sum(p.width[:i])+w*t
            row=direct(i,t,r,x,rule)
            vals=[x1[i]+x2[i+3]]+[v[i]+w[i+3] for v,w in zip(s1,s2)]
            for a,b in zip(vals,[row[0]]+row):
                require(a.overlaps(b) and abs(a-b)<R("1e-45"),("row",count,a,b))
                count+=1
    print("PASS",count,"folded rows against independent formulas")
def values(x,i,t,r):
    v=reference.value(x,i,t,r)
    data=reference.data
    try:
        reference.data=tilt.dot_data
        w=reference.value(x,i,t,r)
        if i==0:w+=(tilt.r0-1)*x**(-p.s)/p.A
    finally:
        reference.data=data
    return v,w
def dot(d,t):
    return 2*reference.G(d,t)-reference.G(d,min(p.u,t))-reference.G(d,min(t,max(R(0),p.u-d)))
def direct(i,t,r,x,rule):
    F=reference.F
    G=reference.G
    v,_=values(x,i,t,r)
    Z=Zd=J=Jd=W=Wd=R(0)
    for j,L in enumerate(p.width):
        for a,b,wt in rule:
            for tau,jac in ((t+r*a,r),(t*b,t)):
                y=sum(p.width[:j])+L*tau
                u,w=values(y,j,tau,1-tau)
                d=abs(x-y)
                tail=int(d>p.u)
                scale=L*jac*wt
                k=scale*F(d)
                Z+=k*F(d)*u
                Zd+=k*F(d)*(w+2*tail*u)
                J+=k*(y-x)*F(y)
                Jd+=k*(y-x)*F(y)*(tail+int(y>p.u))
                lo=min(x,y)
                hi=1-max(x,y)
                M=G(d,hi)-G(d,lo)
                W+=k*(v-u)*M
                Wd+=k*(v-u)*(tail*M+dot(d,hi)-dot(d,lo))
    return [Z,Zd,J,Jd,W,Wd]
def sums():
    _,B,T,_,_,mass,X2,*_=combine()
    U=V=L=X=R(0)
    G,F=reference.G,reference.F
    a,b=values(R(1),2,R(1),R(0))
    count=0
    for t,r,wt in p.mesh(1075,R(".15")):
        for i,w in enumerate(p.width):
            x=sum(p.width[:i])+w*t
            y=sum(p.width[i+1:])+w*r
            v,q=values(x,i,t,r)
            U+=wt*w*p.C*F(x)*F(y)/2*(1+int(x>p.u)+int(y>p.u))
            tx=F(y)*G(y,x)
            dt=F(y)*(int(y>p.u)*G(y,x)+dot(y,x))
            V+=wt*w*(dt*(v-a)+tx*(q-b))
            L+=wt*w*(dt+2*tilt.r0*tx)
            X+=wt*w*x**(-2*p.s)
            count+=1
    for x,y in ((U,B),(V,T),(L,mass),(X,X2)):
        require(x.overlaps(y) and abs(x-y)<R("1e-32"),"outer")
    print("PASS Bdot, Tdot, mass and X2 at",count,"outer points")
if __name__=="__main__":
    independent()
    sums()
