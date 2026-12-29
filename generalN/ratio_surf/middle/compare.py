"""Independent recomputation for selected bang-bang competitors. Numerical only."""
from multi import np,U,B,base,csv,mesh


class Profile:
    def __init__(self,breaks,b):
        self.r = r = np.array([0.,*breaks,1.])
        if np.diff(r).min()<=0:
            raise ValueError(r)
        self.b = b
        self.exp = e = (np.arange(len(r)-1)%2==0).astype(float)*b
        self.c = c = np.ones(len(e))
        for k in range(len(e)-2,-1,-1):
            c[k] = c[k+1]*r[k+1]**(e[k]-e[k+1])
        self.A = self.mass(2)
        self.M4 = self.mass(4)

    def mass(self,power):
        p = 1-power*self.exp
        return (self.c**power/p)@(self.r[1:]**p-self.r[:-1]**p)

    def f(self,x):
        k = np.searchsorted(self.r[1:],x)
        return self.c[k]*x**(-self.exp[k])

    def G(self,d,p):
        q = 1-self.b
        def primitive(t,a,b,z):
            if a and b:
                return (t*(t+z))**q/q
            if a:
                return t**q*(2*t/(q+1)+z/q)
            if b:
                return (t+z)**q*(2*(t+z)/(q+1)-z/q)
            return t*(t+z)
        out = np.zeros_like(d)
        for i,ai in enumerate(self.exp):
            for j in range(i,len(self.exp)):
                lo = np.maximum(self.r[i],self.r[j]-d)
                hi = np.minimum(np.minimum(self.r[i+1],self.r[j+1]-d),p)
                sel = hi>lo
                if not sel.any():continue
                fn = lambda t:primitive(t[sel],ai,self.exp[j],d[sel])
                out[sel]+=self.c[i]*self.c[j]*(fn(hi)-fn(lo))
        return out


def rule(breaks,n):
    cuts = np.unique(np.round([0.,.5,*[min(x,1-x) for x in breaks],.002,.01,.05,.15,.25],14))
    g,w = np.polynomial.legendre.leggauss(n)
    x = cuts[:-1,None]+np.diff(cuts)[:,None]*(g+1)/2
    w = np.diff(cuts)[:,None]*w/2
    u = .5*(g+1)
    x[0] = cuts[1]*u**4
    w[0] *= 4*u**3
    x,w = x.ravel(),w.ravel()
    xx = np.r_[x,1-x[::-1]]
    if np.any(np.diff(xx)<=0):
        raise ArithmeticError("duplicate quadrature nodes")
    return xx,np.r_[w,w[::-1]]


def value(F,x,w):
    i,j = np.triu_indices(len(x),1)
    d = x[j]-x[i]
    f,fd = F.f(x),F.f(d)
    K = np.zeros((len(x),len(x)))
    K[i,j] = K[j,i] = fd**2
    K *= -w
    K[np.diag_indices(len(w))] = -K.sum(axis=1)
    z = np.linalg.solve(K+w,f**2-w@(f**2))
    z1 = (1-F.A+(w*f[::-1]**2)@z)/F.A
    B0 = .5*(w*f)@f[::-1]
    T = w*f[::-1]*F.G(x[::-1],x)
    W = fd*(F.G(d,x[::-1][j])-F.G(d,x[i]))
    p = 2*z-z[::-1]
    E = d*fd*f[i]*f[j]
    val = B0+T@(z-z1)+(w[i]*w[j])@(E*(p[i]-p[j])-W*(z[i]-z[j])**2)
    return val-T.sum()*(F.M4-w@(f**4))/F.A**2


def gaps(cuts,n):
    x,w = rule([*cuts,U],n)
    y = value(Profile(cuts,B),x,w)
    ref = value(Profile([U],B),x,w)
    return ref,y,y-ref


def cases():
    for m in (8,16,24):
        r = mesh(m)
        for i in (m-1,m):
            yield f"forced-{m}-{i}",r[i:i+3]
    for width in (.05,.01,.005,.001,.0005,.0001,.00005,.00001):
        yield f"swap-{width}",[U-width,U,U+width]
    yield "five",[.15,.25,.6,.85,.9]
    yield "seven",[.05,.12,.35,.4,.7,.75,.9]
    yield "eleven",[.1,.17,.2,.22,.28,.34,.55,.66,.72,.84,.9]


if __name__=="__main__":
    with (base/"refine.csv").open("w",newline="",encoding="ascii") as f:
        out = csv.writer(f,lineterminator="\n")
        out.writerow(["case","nodes_per_cell","ref","H","difference","breakpoints"])
        for name,u in cases():
            print(name,end=" ")
            for n in (6,12,24,36):
                ref,y,gap = gaps(u,n)
                if not np.isfinite(gap+ref+y):
                    raise ArithmeticError((name,n))
                print(f"{gap:.10g}",end=" ")
                out.writerow([name,n,ref,y,gap," ".join(map(str,u))])
            print(flush=True)
