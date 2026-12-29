"""Separate consistency checks for the stored certificate and constants."""
from pathlib import Path
import csv
from fractions import Fraction as Q
from mesh import R,point,adjoint,rb,b,s,l,h,u,A,I0,J0,ML,boxes,singular,true_b,true_u,true_C,true_A,true_I,need
N=8192
S=2**18
def check_surface():
    with Path(__file__).with_name("density.csv").open(encoding="ascii") as fp:
        rd=csv.reader(fp)
        first=next(rd)
        rows=[list(map(int,row)) for row in rd]
    need(len(rows)==N-5,"count")
    total=0
    prefix={2:0}
    center=[]
    for j,(i,single,d,t,w,z,cross) in enumerate(rows,2):
        need(i==j and single+d+t+w==z,"density sum")
        total+=z
        prefix[j+1]=total
        if 100*(i+1)>65*N and 100*i<68*N:center.append(z)
    k=5457
    need(k<true_u*N<k+1,"switch cell")
    left=min(prefix[k]-v for i,v in prefix.items() if 100*i<=65*N)
    right=min(v-prefix[k+1] for i,v in prefix.items() if 100*i>=68*N)
    need(100*left>N*S and 100*right>N*S and min(center)*2>3*S,"integrals")
    print("integer margins",left,right,min(center))
    print("PASS exact prefix integrals and all cell sums")

def check_trial():
    v,la,f,p=boxes(N)
    h0=R(1)/N
    av,al,vv,vl,v2,l2=singular(N,v,la)
    need(abs(av)<200 and abs(al)<200 and abs(vv)<1e5 and abs(vl)<1e5,"moments")
    X=h0**(-b)
    need(X>7 and h0**(-s)/A>4,"first cell signs")
    need(6+X-R(".6")*X**2<0 and X>1,"lambda sign")
    need(max(float(t.abs_upper()) for t in f)<10,"F upper")
    need(max(float(t.abs_upper()) for t in p)<100,"P upper")
    count=0
    for j in range(N):
        for frac in (1,3):
            x=(4*j+frac)*h0/4
            k=0 if x<l else (1 if x<u else 2)
            t=(x-(0,l,u)[k])/(l,h,l)[k]
            P=point(t,1-t)
            z=P[4][k]
            lam=adjoint(t,1-t,P)[k]-ML
            if j==0:
                z-=x**(-s)/A
                lam-=2*(J0*x**(-b)-I0*x**(-s)/A)/A
            if j==N-1:
                lam-=(J0*(1-x)**(-b)-I0*(1-x)**(-s)/A)/A
            need(v[j].contains(z) and la[j].contains(lam),"trial crosscheck")
            if j:
                F=(x.min(true_u))**(-true_b)
                need(f[j].contains(F) and p[j].contains(F**2),"powers")
            count+=1
    print("PASS nominal trial and powers at",count,"interior points")

def check_constants():
    z=Q(2,10**9);e=Q(4,10**7);z1=Q(1,10**8)
    total=8*e+Q("1.2")*(4*z+2*z1)+16*(Q("2.1")*e+3*z)
    total+=3*Q("2.3")*(4*z+z1)+24*Q("4.2")*z
    need(total<Q(3,10**5),"global")
    root=Q("0.18")
    need(root**2>Q("0.03"),"center length")
    central=Q("2.6")*e+Q("1.56")*(z+z1*root)+Q("2.6")*4*(Q("2.1")*e+3*z)*root
    central+=3*Q("1.2")*(2*(4*z+2*z1+2*34*z)+6*4*z)
    need(central<1/Q(10**5),"center")
    print("global and central transfer bounds",float(total),float(central))
    print("PASS transfer estimates")
def radius_check():
    eta=R("1e-18")
    # The small numbers in this chapter are positive real powers, not double literals.
    xi=R("1e-490")
    step=R("1e-19")
    size=R("1e-509")
    need(2*R("1e-510")<size and size<xi*R("1.0001e-19"),"profile radius")
    diff=R("1.21")*xi**R(".04")/R(".08").sqrt()
    pnorm=true_C**2*(1-true_u+true_u/(1-4*true_b)).sqrt()
    need(pnorm<R("3.6") and diff<R("1.1e-19"),"norm near origin")
    need((2*step).exp()-1<R("2.1e-19"),"exponential")
    need(diff+R("2.1e-19")*pnorm<eta,"P norm")
    need(2*true_I/((true_A+eta)**2)-22*eta>R(".6"),"singular coefficient")
    need(R("1e-24")**(-true_b)*(-step).exp()>10**5,"lower origin amplitude")
    terms=[
        4+3*11*Q("4.1")+3*Q("2.3")*36+3*8*3*Q("2.1")+3*Q("2.3")*3*10,
        3*32*Q("2.1")**2+3*8*Q("4.2")*10,
        2*(Q("3.1")+4*400),
        2*(4*Q("2.1")*Q("3.1")+8*10*Q("3.1")+8*Q("2.1")*400),
        2*(7*4*Q("5.1")+Q(".6")*Q("5.1")+Q(".6")*4*36)]
    need(sum(terms)<10**5,"sensitivity transfer")
    omega=R("1e-11")
    need(R(".12")*true_C**3-R(".015")-2*R("1e-13")/omega>0,"central derivative")
    need(omega/2-R("1e-13")>true_C**3*R("1e-12"),"outer signs")
    print("origin norm",diff,"sensitivity multiplier",sum(terms))
    print("PASS local radii d <= 1e-510 or weighted d <= 1e-19")
if __name__=="__main__":
    check_surface()
    check_constants()
    radius_check()
    check_trial()
