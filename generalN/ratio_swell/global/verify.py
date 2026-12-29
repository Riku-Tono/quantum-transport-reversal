"""Check bounds for removing intermediate slope changes at the candidate exponent.

Uses Arb for the trial functions, powers and square roots. The CSV is the
existing certified floor for the sensitivity of the one-breakpoint profile.
"""
from pathlib import Path
from fractions import Fraction as Q
import csv
import sys

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "ratio_crest" / "sensitivity"
sys.path.insert(0, str(SOURCE))
sys.path.insert(0, str(HERE.parents[2] / ".codex_math_dependencies"))
import mesh

R = mesh.R


def require(ok, label, *values):
    if not ok:
        raise ArithmeticError(label, *values)


def show(label, *values):
    print(label, *(v.str(10) if isinstance(v, R) else str(v) for v in values), flush=True)


def reference():
    N = 8192
    v, l, _, _ = mesh.boxes(N)
    *_, v2, l2 = mesh.singular(N, v, l)
    z = (v2 - mesh.MV**2).sqrt() + R("2e-9")
    lam = (l2.sqrt() + R("4e-7")) / mesh.true_C
    end = abs(mesh.V1-mesh.MV)+R("1e-8")
    require(z < R("1.709") and lam < R("1.956") and end < R(".554"),
            "trial norms", z, lam, end)
    left = N*16//100 + 1
    right = N*19//100
    require((right-left)*1000 > 29*N and
            all(x - mesh.MV < R(".47") for x in v[left:right]), "local reference")
    show("base upper L2(z), L2(lambda), |z(1)|", z.upper(), lam.upper(), end.upper())
    require(v2 < R("1.75")**2 and l2<R("2.15")**2 and -1<mesh.V1<0,
            "uncentered trial norms")
    require(2*mesh.I0/mesh.A**2>R(".6") and 2*mesh.J0/mesh.A<1 and 1/mesh.A<R(".6"),
            "trial singular coefficients")
    b, u, scale = mesh.true_b, mesh.true_u, mesh.true_C
    s = 2*b
    A = 1+s*u/(1-s)
    m4 = 1 + 2*s*u/(1-2*s)
    I = mesh.true_I/scale**3
    require(R(".666")<u<R(".667") and R(".2296")<b<R(".23") and scale**3<R("1.324"),
            "anchor")
    return b, u, scale, A, m4, I


def density():
    N, S = 8192, 2**18
    with (SOURCE/"density.csv").open(encoding="ascii", newline="") as inp:
        rows = list(csv.DictReader(inp))
    require([int(t["cell"]) for t in rows] == list(range(2, N-3)), "coverage")
    a = [0]*N
    for t in rows:
        j = int(t["cell"])
        a[j] = int(t["lower"])
        require(a[j] == sum(int(t[k]) for k in ("single", "d", "t", "w")), "density row")
    c = 5457
    require(R(c) < mesh.true_u*N < c+1 and a[c]>0, "root cell")
    C3 = Q("1.324")
    left = [0]*N
    right = [0]*N
    for j in range(c-1,1,-1):
        left[j] = left[j+1]+a[j]
    for j in range(c+1,N-3):
        right[j+1] = right[j]+a[j]
    def lower(v):
        return (Q(v,S*N)-Q(".00003"))/C3
    for pos, floor in ((10,"3.60"), (24,"1.95"), (34,"1.19"), (43,".70"), (52,".352"), (54,".29")):
        stop = (pos*N+99)//100
        margin = lower(min(left[2:stop+1]))
        require(margin>Q(floor), "left margin", pos, float(margin))
        print("left <= .%02d, lower > %s" % (pos, floor))
    for start, stop, floor in ((810,990,".171"),(990,998,".157")):
        margin = lower(min(right[N*start//1000:(N*stop+999)//1000+1]))
        require(margin>Q(floor), "right margin", float(margin))
    # Primitive bound over the first two cells.
    h=R(2)/N
    require(R("1.21")/R(".77")<R("1.58") and 2*R("1.58")+6*h<R("3.2"),
            "small d triangle")
    require(4*(1+h)+8*h<R("4.1") and 4+12*h<R("4.1"), "small d variables")
    require(R("3.2")*(4*R("1.75")**2+1)+R("1.58")*4+
            4*R("4.1")*R("1.75")+2*12+R("1.21")<120,"small d residual")
    require(6+3+4*R("1.75")*R("2.15")<25 and 2+4*R(".6")<5,"small d density")
    def primitive(t):
        return sum(c*mesh.moment(R(g),t) for c,g in (
            (-R("1.2"),".918"), (5,".69"), (50,".46"), (120,".23")))
    require(max(primitive(R(1)/65536),primitive(h)) < -R("4.87") and
            Q("4.86997")/C3 > Q("3.60"), "left primitive")
    # Transfer a pointwise lower bound only on [.54,.70].
    err, ez, e1 = map(R, ("4e-7", "2e-9", "1e-8"))
    j = R("2e-10")
    tj = j.sqrt()
    require(R(".54")**(-R(".46"))<R("1.34") and R(".54")**(-R(".23"))<R("1.16")
            and R(".3")**(-R(".46"))<2 and 1/(R(".70")*R(".30"))<5, "central trial")
    avg = (2*R("1.34")*(err+R(".6")*(ez+e1*tj)+4*(R("2.1")*err+3*ez)*tj)
           +3*R("1.16")*(2*(4*ez+2*e1+68*ez)+24*ez))
    floor = R(min(a[54*N//100:(70*N+99)//100])) / S
    require((floor-avg/tj-R(".1"))/R("1.324")>R("1.15"), "pointwise",floor,avg)
    # Average density from a moving center c' to a point outside [.54,.70].
    # c' lies in [.663,.670]. The prefix up to .670 already has the pointwise bound.
    k = (67*N+99)//100
    cost = 0
    for j in range(k, (81*N+99)//100):
        require(a[j] > 0, "positive floors")
        if j >= 70*N//100:
            require(lower(cost) > Q("1.13")*Q(j+1-k,N), "average",j)
        cost += a[j]
    print("PASS anchor signs, central density and integrated slope 1.13")


def constants(data):
    b,u,scale,A,m4,I = data
    q = R(".77")
    require(R(2)**R(".46")/R(".54")<R("2.55") and
            1/q/(1+2*q).sqrt()<R(".82"), "row and mixed")
    require((1/R(".54")-1/R("1.54")).sqrt()/q<R("1.45")
            and 2*R(".738")**2<R("1.05")**2, "T,e")
    for small in (False,True):
        # Coarser constants also apply over each initial segment of the path.
        if small:
            d,p,x,V,E,y,L0 = map(R,(".001","2.95","1.73","2.5","2.1","2.05","3.31"))
            amin,amax,imax,C,hh = map(R,("1.55","1.58",".85",".55",".1"))
        else:
            d,p,x,V,E,y,L0 = map(R,(".01","3","1.77","2.56","2.14","2.29","3.70"))
            amin,amax,imax,C,hh = map(R,("1.53","1.60",".86",".56",".3"))
        ratio = d.exp()
        require(amin < A/ratio**2 and A*ratio**2<amax and I*ratio**3<imax and
                I/A*ratio**5<C, "moments",d)
        require(m4*ratio**4<p**2 and m4*ratio**4-amin**2<V**2 and V*x<E**2, "variance")
        require(R("2.55")*u**(2*b)*ratio**2<R("2.6") and R("2.6")*y*y<L0**2,
                "lambda energy")
        require(scale*ratio/q*R(".229")**R(".229")*R(".771")**R(".771")<R(".86"),
                "quadratic form")
        P = hh+2*R(".82")*x*E
        first = R("1.5")*P+2*imax+p*y+E*L0
        direct = R("2.25")*P+12*imax+p*y+E*L0
        residual = (R("1.5")*(R("1.45")+3*R("1.05"))+R("3.5")*C*p+
                    3*R(".82")*x+L0)
        dx = p+E
        dl = residual+2*R(".86")*dx
        require(R("1.709")+dx*d<x and R("1.956")+(dl+y/2)*d<y,
                "norm bootstrap",x,y,dl)
        require((first+R("1.5")*hh)*d < hh, "height bootstrap")
        def B(r,t):
            return direct+residual*(r+t)+2*R(".86")*r*t
        show("distance, height derivative, residual, Hessian",d,first+R("1.5")*hh,residual,B(dx,dx))
        if not small:
            require(first+R("1.5")*hh<27 and B(dx,dx)<300,"outer constants")
            continue
        require(first+R("1.5")*hh<24 and B(dx,dx)<285 and residual<R("20.15"),
                "inner constants")
        for r,cap in ((".52","3.86"), (".54","3.70"), (".81","1.98"),(".99","1.08")):
            t = R(r)
            p0 = max(1,(u/t)**(2*b))*ratio**2
            require(p0*(1+R("2.9")*(1-t)*x) < R(cap), "step", t)
        require(B(dx,R("3.86"))<251 and B(R("3.70"),R("1.98"))<165
                and B(R("3.70"),R("1.08"))<142, "mixed Hessians")
        require(R(".554")+(2+V*dx/amin)*d<R(".57") and x*x+R(".57")**2<R("1.83")**2,
                "Z and endpoint")
        require(R(".47")+(R("2e-9")+dx*d)/R(".029").sqrt()<R(".6"), "z pointwise")
        require((u/R(".54"))**(2*b)*ratio**2<R("1.11") and
                (u/R(".19"))**b*ratio<R("1.35"), "pointwise profile")
    print("PASS both sets of uniform derivative estimates")


def density_change():
    a,c = R(".54"), R(".81")
    q, amin, amax, coeff = map(R,(".77","1.55","1.58",".55"))
    P,F,G = map(R,("1.11","1.06","1.35"))
    x,y,Z,w0,W,z,e = map(R,("1.73","2.05","1.83",".57",".60","3.70","26.6"))
    m,K,M,U = map(R,("2.55","4.18","1.02","1.79"))
    require(P<F**2 and 2*R("2.95")**2<K**2, "row K")
    require((m*(c**R("2.54")+(1-c)**R("2.54"))/R("2.54")).sqrt()/q<M and
            m.sqrt()*c**q/q<U, "row W")
    require(R("20.15")+2*R(".86")*z<e,"lambda derivative")
    T = 2*(F+G)/q
    ell = (T+coeff*G**2+2*(M*W+U*x)+K*y)/amin
    dz = (2*P*(1+w0+2*W*(c-a))+K*z)/amin
    dz1 = 2 + R("2.5")*z/amin
    dl = (R("1.5")*T+R("3.5")*coeff*G**2+2*(R("1.5")*(M*W+U*x)+M*dz+U*z)
          +m*ell+K*(y+e))/amin
    first = (R("1.5")*F*G+2*P*(ell+dl+coeff*(R("3.5")*(1+W+w0)+dz+dz1)
                                  +2*(x*y+z*y+x*e)))
    G1 = (1-a)**q/q
    G2 = (1+c*F)*G1
    G3 = R("1.5")*c*(amax-(1-c))
    T2 = (1+c)*F*amax.sqrt() + 2*c*(R(2)**R(".92")/a).sqrt()
    E0 = F*(1-a)**(1+q)/(1+q)+c*amax/2
    E1 = 2*c*F*amax.sqrt()+F*(1-a)**(q+R(".5"))/(1+2*q).sqrt()+c**q*amax.sqrt()
    tri = F*((G1+G2+G3)*(R("1.5")*(w0+Z**2)+dz1+4*Z*z)
             +(G1+3*E0)*(R("1.5")*W+dz)+(T2+3*E1)*(R("1.5")*x+z))
    show("local lambda, dz, dz1, dlambda",ell,dz,dz1,dl)
    show("single, triangle and total density change",first,tri,first+tri)
    require(first+tri<960, "density change")


def prefix(data):
    b,u,scale,A,_,_ = data
    r = R(".002")
    tau = -b*(1-r).log()
    k,L = R(".602"), R(".065")
    D = 1+k+L
    G = r**R(".77")
    p1 = G/R(".77")
    require(tau<R(".0005") and A*R(".021").exp()<1+k and
            (u/r)**b*(-R(".01")).exp()>R("3.75"), "prefix profile")
    require(r**R(".54")/R(".54")<L and p1<R(".011") and
            G<R(".0084") and r**R(".31")/R(".31")<R(".471"), "prefix moments")
    require((2/R(".77")**2+(2*r/R(".54")+1/R("1.54"))/R(".77"))<R("4.4") and
            R("4.4")*G+R("3.4")*r<R(".044"), "prefix W row")
    require((1-r)**(-R(".23"))<R("1.001") and
            R("1.3")/(1-r)+R("1.3")*(1+r+2*G)<R("2.63"), "prefix B, T")
    require(2/(1-r)<R("2.01") and (1+r+2*G)*R("6.25")/R(".77")<R("8.3"),
            "prefix direct Q")
    require(2*R(".471")+R("1.01")*k*R(".011")<1, "prefix direct E")
    coeff=(R(".001")+R("3.63")*k+G+R("26.6")*r+R("5.3")*r*k*k+R("8.3")*G)
    require(coeff<R("2.35"), "prefix direct")
    I = R(".5")+R(".525")*k
    X = 1/R("3.75")
    gap = 1/R(".0816")-1/R(".54")
    require(gap>D**2*X**2/R(".54") and R(".525")*(1+L)<2*R(".456"), "prefix monotonicity")
    bound=(-4*(I-R(".044"))*gap/D**2+6*R(".65")*X/R(".31")
           +R("2.35")*X**3/R(".77")+X**2/R(".54")*
           (4*I+R("4.72")*(L+k*(1-1/D)))+139*r.sqrt())
    require(bound < -1, "prefix",bound)
    show("prefix R, S/(r M^4) upper",r,bound)


def gap(data):
    beta,u,_,A,_,_=data
    b = R(".229")
    db = beta-b
    k,L,r = map(R,(".64",".065",".002"))
    M = R("3.72")
    D=1+k+L
    I=R(".5")+R(".525")*k
    G=r**R(".77")
    require(A*R(".04").exp()<1+k and (u/r)**beta*(-R(".02")).exp()>M,
            "gap anchor")
    require(2*R(".471")+R("1.01")*k*R(".011")<1 and
            R(".001")+R("3.63")*k+G+R("26.6")*r+R("5.3")*r*k*k+R("8.3")*G<R("2.5"),
            "gap direct")
    gamma=1/R(".0816")-1/R(".54")
    require(gamma>D**2/M**2/R(".54"),"gap I sign")
    c=(0,-R("2.5")/R(".77"),-(4*I+R("4.72")*(L+k*(1-1/D)))/R(".54"),
       -6*R(".65")/R(".31"),4*(I-R(".044"))*gamma/D**2)
    lo=sum(c[j]/M**(4-j) for j in range(1,5))-139*r.sqrt()
    require(lo>1 and db*4*c[4]/(1-4*b)<R(".35"),"prefix calibration")
    show("gap prefix coefficient lower, derivative cost upper",lo,db*4*c[4]/(1-4*b))
    for t,J,limit,cap in ((R(1)/65536,44,".0182",".0114"),
                          (R(1)/4096,34,".0178",".0127"),
                          (r,23,".0168",".0131")):
        require(R(cap)+db*(u/t).log()<R(limit),"gap conversion",cap)
        for delta,min_h in ((".01",".028"),(".015",".009"),(limit,".0005")):
            d=R(delta)
            m=(u/t)**beta*(-d).exp()
            gain=t*db*(sum(c[j]*m**j/(1-j*b) for j in range(1,5))
                       -139*t.sqrt()*m**4/(R("1.5")-4*b))
            loss=db*J-145*d*d
            result=gain+loss*(-R("1.5")*d if loss>0 else R("1.5")*d).exp()
            require(result>R(min_h),"gap lower",t,d,result)
            show("gap t, d_beta, left gain, H lower",t,d,gain,result)

    # The oscillation of the centered log ratio is max(left, right).
    # A larger left deficit reduces the lower endpoint but not the mass cap.
    u0 = (u/r)**beta
    require(u0*(-R(".025")).exp()>R("3.70") and
            gamma>D**2/R("3.70")**2/R(".54"), "wider prefix")
    lo2=sum(c[j]/R("3.70")**(4-j) for j in range(1,5))-139*r.sqrt()
    require(lo2>R(".99"),"wider calibration")
    for cap,balance in ((".0172",None),(".0168","0"),(".020",".015"),(".025",".0108")):
        d=R(cap)
        m=u0 if balance is None else u0*(-d).exp()
        gain=r*db*(sum(c[j]*m**j/(1-j*b) for j in range(1,5))
                       -139*r.sqrt()*m**4/(R("1.5")-4*b))
        extra=R(0)
        if balance not in (None,"0"):
            require(R("3.6")<290*R(".0168"),"decreasing")
            extra=R("3.6")*(d-R(balance))
        loss=db*23+extra-145*d*d
        bound=gain+(R("1.5")*d).exp()*loss
        require(loss<0 and bound>R(".0005"),"separate sides",cap,bound)
        show("separate sides", "right" if balance is None else "left", cap, "H lower",bound)
    require(db*(u/r).log()<R(".00369"),"left conversion")


def projection():
    for d,bound,slope,first in ((".01","3.60",300,27),(".0055","1.95",300,27),
                                (".0034","1.19",300,27),(".002",".70",300,27),(".001",".352",285,24),
                                (".001",".29",251,24)):
        delta = R(d)
        # Centered gradient controls descent. A noncentered gradient is used
        # only for excluding an additional stationary point.
        f = (R("1.5")*delta).exp()
        need = R(bound) - f*delta*(slope + R("1.5")*first)
        require(need > R(".001"), "left",d,need)
        require(R(bound)-f*delta*slope>R(".005"), "descent on left")
    factor = R(".0015").exp()
    require(R(".171")-factor*R(".165")>R(".005") and
            R(".157")-factor*R(".142")>R(".005"), "right")
    b,u=mesh.true_b,mesh.true_u
    stretch = (R(".001")/b).exp()
    require(R(".663")<u/stretch and u*stretch<R(".670"), "replacement location")
    require(R("1.13")-factor*R(".96")>R(".16"), "slope throughout transport")
    require(R(".73")*R(".4145")>R(".30"), "one-breakpoint normalized growth")
    rate = R(".23")/R(".54")
    coefficient = 1/(4*rate/R(".16")+rate**2/R(".30"))
    require(coefficient/factor**2>R(".085"), "central comparison")
    all_factor = (R("1.5")*R(".01")).exp()
    require(R(".005")/all_factor>R(".085")*R(".02") and
            R(".085")/all_factor>R(".083"), "outer cost")
    require(R(".083")*R(".021")<2/R(385), "unweighted distance")
    show("central quadratic coefficient before scaling",coefficient)


def main():
    data = reference()
    density()
    constants(data)
    density_change()
    prefix(data)
    gap(data)
    projection()
    print("PASS profile reduction and stationary exclusion, delta <= 0.001")
    print("PASS extended reduction with cumulative errors 0.01, 0.0055, 0.0034, 0.002, 0.001")


if __name__ == "__main__":
    main()
