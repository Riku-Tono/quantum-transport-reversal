"""Rational bounds for derivatives, finite-sum errors and general-profile exclusion."""
import csv
from fractions import Fraction as Q
from pathlib import Path

def need(x,m):
    if not x: raise ArithmeticError(m)

def derivative():
    b=Q(".23")
    a=1-2*b
    z,A,W,I,p,F,e,L=map(Q,("2.332","1.86","1.3","1.122","1.91","1.37","1.05","8.04"))
    d=1+2*z
    g=p*d+z+2
    k=p*(2*d)+2*p*d+2*g
    need(2*Q(".738")**2<e**2,"absolute E norm")
    T=W*F
    dh=4+9*(I*(A-1)+3*e*z)+6*((T+3*e)*d+I*g)+(T+3*e)*2*d+I*k
    dq=W*(9*z*z+12*z*d+2*d*d+4*z*d)
    need(dh+dq<950,("fixed direction",dh+dq))
    K=Q("5.4")
    Z=Q("2.5")
    need(2*p*p-1+2*Z*Z+2*Z*p<K*K,"density row")
    mixed=2*K*L+4*W*(F*Z+(A-1)*W)+4*W+18+2*Q(".605")
    # direct triangle contributions at d=u, t=u, w=u
    D=2*W*(Z+Z**2)+3*F*Z
    T0=2*(F*Z+W*Z**2)+2*W*(A-1)+F*Z
    X=2*(Q("1.93")*Z+A*Z**2)+2*F*Z
    need(mixed+D+T0+X<270,("density bound",mixed+D+T0+X))
    cap=b*b*(dh+dq)+b*(mixed+D+T0+X)
    need(A+3*I*(A-1)+9*Q(".738")*z+3*W*z*z+(Q("3.54")+z)*L+2*I<92,"general S bound")
    need(cap<120,"curvature")
    need(Q("0.5")-Q(".605")*Q(".08")*(Q("11.5")-2*Q(".459")/Q(".541"))>Q(".04")*Q(".667")**2,"small breakpoints")
    print("upper bound on second log-breakpoint derivative",cap)

def quad():
    need(32*3**11+2<6000000,"trial strip")
    nu=6000000
    z=3*2*nu*19
    j=3*3*2*2*2
    u=3*160*nu*12
    need(z*9<10**10 and j*9<2000 and u*9<4*10**11,"inner strip")
    need(9*(24*nu+z+4000)**2<10**19,"residual strip")
    need(9*(nu*u*13+10**15)<3*10**19,"H strip")
    need((Q("2.6")*32+33*19+10)**2<600000,"residual tail")
    need(6*33*3<650 and 6*2<24 and 6*2*33*4<3000,"inner tails")
    need(1156*Q("2.6")+20+33*Q("1.3")*8*33<30000*Q(".54"),"quadratic tail")
    need(Q("1.3")*(99+33+33)+1<750*Q(".31"),"linear tails")
    need((Q("1.91")/Q(".77")+4/Q(".73")+2*Q("2.332")+Q(".001"))/Q(".77")<17,"trial transfer")
    print("PASS quadrature and transfer constants")

def stationary():
    base=Path(__file__).resolve().parents[2]/'ratio_crest'/'sensitivity'
    S,N=2**18,8192
    with (base/'density.csv').open(encoding='ascii',newline='') as stream:
        table=list(csv.DictReader(stream))
    need([int(e['cell']) for e in table]==list(range(2,N-3)),'coverage')
    lower=[0]*N
    for e in table:
        k=int(e['cell'])
        lower[k]=int(e['lower'])
        need(lower[k]==sum(int(e[t]) for t in ('single','d','t','w')),'entry')
    c=5457
    left=N*60//100
    right=(N*75+99)//100
    Dmin=Q(min(lower[left:right]),S)
    need(Dmin>Q("1.47"),"central density")
    v=0
    for x in range(c-1,1,-1):
        v+=lower[x]
        if x<=left+1:need(v>Q('.17')*S*N,'left')
    v=0
    for x in range(c+1,N-3):
        v+=lower[x]
        if x>=right-2:need(v>Q('.15')*S*N,'right')
    z,l,A,Ap,T,G,Ez,El,P,M,K=map(Q,("2.1","3.1","1.5","1.86","1.8","1.3","2.8","8","3.54","2.6","5.1"))
    dz,dl,dz1=map(Q,("6.34","54","22"))
    C=Q(".6")
    need(P+Ez<=dz and El+6*T+2*G*(A*Ez+dz)+Q("3.5")*C*P<dl,"variation")
    need(1+Ap+P*(z+dz)<A*dz1,"endpoint")
    eps=Q(".0001")
    need(Q("2.01")+dz*eps<z and Q("3.01")+eps*(dl+l/2)<l,"bootstrap")
    H=A*(1+T*z+1+3*T*z+G*Ez**2)+4*T*dz+dz1+2*G*Ez*dz
    mixed=(A*A + A*(A*(T*z+1)+T*dz+dz1)+A*T*3*(A*z+dz)
           +A*G*(A*Ez**2+2*Ez*dz)+P*(l+dl)+Ez*El+dz*El+Ez*dl
           +C*(Q("3.5")*(1+P*z+Ap)+P*dz+Ap*dz1))
    need(mixed+A*H<1000,("S variation",mixed+A*H))
    need((Q(".15")-Q(".00003"))/Q("1.331")>eps*1000+Q(".01"),"outer signs")
    m,p0,y,dy,L,Ld=map(Q,(".86","2.1","4.3","39","55","590"))
    need(p0+Ap+M*y+K*(z+dz)<A*dy,"row z")
    need(8+C*p0+2*G*(M*y+K*z)+K*l<A*L,"row lambda")
    need(12+Q("3.5")*p0*C+2*G*(A*(M*y+K*z)+M*dy+K*dz)+M*L+K*(l+dl)<A*Ld,"row lambda change")
    need(2*Q("2.5")*2*dz<64,"R change")
    first=A*Q("1.15")*Q("1.45")+2*Q("1.32")*(L+C*(1+y+m)+2*z*l+Ld+C*(Q("2.5")*(1+y+m)+dy+dz1)+2*(dz*l+z*dl))
    triangle=3*Q("1.15")*(A*(8*8+2*Ap*(m+Q("6.25")))+3*73+5*23+2*Ap*(dz1+64))
    need(first+triangle<5500,("D variation",first+triangle))
    Z,E,Z1=map(Q,("2e-9","4e-7","1e-8"))
    sqj=Q(".000015")
    avg=Q("2.6")*E+Q("1.56")*(Z+Z1*sqj)+Q("10.4")*(z*E+3*Z)*sqj+3*Q("1.2")*(2*(4*Z+2*Z1+2*34*Z)+6*4*Z)
    need(avg<Q("2.6e-6"),"trial average")
    need((Dmin-Q("2.6e-6")/Q("1.4e-5")-Q(".11"))/Q("1.331")-eps*5500>Q(".30"),"D lower")
    need(Q(".29")/(4*Q(".23")/Q(".60"))>Q(".18"),"packing")
    need(1/Q(".18")+(Q(".23")/Q(".6"))**2/Q(".25")<1/Q(".15"),"quadratic")
    need(Q(".009")>Q(".3")*eps,"outer cost")
    print("density rows",len(table),"min",Dmin)
    print("changes in S, D after scaling",mixed+A*H,first+triangle)
    print("PASS weighted exclusion radius",eps,"mountain-pass height",Q(".15")*eps**2)

if __name__=="__main__":
    derivative()
    quad()
    stationary()
