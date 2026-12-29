"""Check stronger separation from the full family of single breakpoints."""
import sys, importlib.util
from pathlib import Path
base=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(base/"ratio_swell"/"branch"))
from verify import R,probe,need

def outer():
    path=base/"ratio_reef"/"stationary"/"check.py"
    spec=importlib.util.spec_from_file_location("outer",path)
    c=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(c)
    Q=c.Q
    ideal=c.lebesgue()
    trials=c.inputs()
    tab=c.data((c.home/"sums.txt").read_text("ascii").splitlines())
    cover=[]
    for line in (c.home/"basis.txt").read_text("ascii").splitlines():
        a,b,*d=map(int,line.split())
        ids=c.coef(a,b,d,trials,ideal)
        z=c.L*max(tab[u][0] for u in ids)+Q('1e-15')
        w=c.L*max(tab[u][1] for u in ids)+Q('1e-15')
        need(z<Q('.01') and w<Q('.01'),"trial residual")
        sign=1 if a>200000000 else -1
        margin=c.bernstein(a,b,ids,tab,sign)-87*z-14*w
        cover.append((a,b,sign,margin))
    for a in [c.M//3,c.M//2]:
        left=max(v for u,v,s,_ in cover if v<a)
        right=min(u for u,v,s,_ in cover if u>a)
        ids=sorted(u for u in trials if left<=u<=right)
        need(ids[0]==left and ids[-1]==right,"gap")
        cover.append((left,right,-1,min(c.direct(tab,x,y) for x,y in zip(ids,ids[1:]))))
    for x,y,sgn,bound in [(3000000,7200000,-1,'.0146'),
            (7200000,188009100,-1,'.0345'),(211709100,299400000,1,'.0345')]:
        current=x
        for a,b,s,v in sorted(cover):
            if s!=sgn or a<x or b>y: continue
            need(a==current and b>a and v>Q(bound),("position",a,b))
            current=b
        need(current==y,"coverage")
        print(x,y,"in units 1/300000000, |S| >",bound)

def run():
    m=R(".000055")
    T=(m*R("1.5")).exp()
    need(R(".23")*R(".0094")/R(".656")+2*m<R(".00348"),"switch")
    need(R(".23")*R(".039501")/R(".626")+2*m<R(".015"),"central")
    s=R(".015")
    p2=(1+R(".024")*R(".92")/R(".08"))*(4*m).exp()
    need(p2<R("1.14")**2 and p2-1<R(".54")**2,"short norms")
    need(R("1.45")+3*R(".738")+R(".605")*R("1.14")+R("1.64")*R(".54")<R("5.3"),"short adjoint")
    need(R("1.56")*(-2*s).exp()>R("1.51") and R("2.92")*(2*s).exp()<R("3.02"),"moments")
    need(R(".832")*(3*s).exp()<R(".875") and R(".875")/R("1.51")<R(".58"),"integrals")
    need(R("2.2")*(2*s).exp()<R("2.27") and R(".715")*(5*s).exp()<R(".9"),"operators")
    need((R("3.02")**2-R("1.51")**2).sqrt()*R("1.8")<R("2.2")**2,"energy")
    need(R("2.27")*R("2.47")**2<R(4)**2,"adjoint")
    need((2*s).exp()*(R(".667")/R(".626"))**R(".46")*(1+R("2.9")*R(".374")*R("1.8"))<R("3.15"),"response")
    for key,x,e,y,j,p,I,C,v,gamma,cap in [
      ("short",".54",".54","5.3","5.3","1.14","1.122",".605","1.68","1.3","118"),
      ("global","2.332","2.332","8.04","8.04","3.54","1.122",".605","5.872","1.30","618"),
      ("central","1.8","2.2","2.47","4","3.02",".88",".58","3.15",".90","295")]:
        x,e,y,j,p,I,C,v,gamma=map(R,[x,e,y,j,p,I,C,v,gamma])
        q=R(".82")*x*e
        p0=(R(".5")+2*q) if key=="central" else (1+I*R(".86")+3*R("1.05")*x+q)
        K=p*y+e*j
        g=R("1.5")*p0+2*I+K
        H=R("2.25")*p0+12*I+K
        W=R("1.5")*R("4.6")+R("3.5")*C*p+3*R(".82")*x+j
        B=H+W*(v+p+e)+2*gamma*v*(p+e)+R("1.5")*g
        need(B<R(cap),key)
        if key=="central":
            need(R("1.71")+s*(p+e)<x,"primal")
            need(R("1.956")+s*(W+2*gamma*(p+e)+y/2)<y,"adjoint")
            need(s*(g+R(".75"))<R(".5"),"functional")
        print(key,"sensitivity factor",B.str(9))
    for width,bound,range_ in [(".70",".63",".0275"),(".965",".46",".038")]:
        need(R(".0395")*R(width)>R(range_)+R(".0000003"),"central coverage")
        ratio=min(probe(R(2*j+1,1)*R(width)/2048)[2] for j in range(-1024,1024))
        need(ratio>R(bound),"derivative")
        print("radius",range_,"ratio",ratio.str(9))
    outer()
    checks=[(118,R(".0146")),(618,R(".0345")),
            (295,R(".626")*R(".17")*R(".038")/R(".23")),
            (295,R(".626")*R(".46")*R(".0275")/R(".23")),
            (295,R(".638")*R(".63")*R(".0094")/R(".23"))]
    margin=min(a-m*T*b for b,a in checks)
    need(margin>R(".00015"),"exclusion")
    print("minimum margin",margin.str(10))
    print("PASS separation from arbitrary single breakpoint > 0.000055 when H >= 0")
if __name__=="__main__":
    run()
