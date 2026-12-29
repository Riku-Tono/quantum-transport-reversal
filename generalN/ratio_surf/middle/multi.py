"""Discrete adjoint search over independent log-slope intervals. No certification."""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
from pathlib import Path
import csv
import numpy as np

base = Path(__file__).resolve().parent
B = .22963485289499074
U = .66619729175


def quadrature(cuts, n, tail):
    """Reflect the mesh exactly. A graded Gauss rule integrates the two ends."""
    e = np.unique(np.round(np.minimum(cuts, 1-cuts), 14))
    e = np.unique(np.r_[e, .5])
    if (e[0] != 0 or e[-1] > .5 or np.diff(e).min() < 1e-9):
        raise ValueError(e)
    g,w = np.polynomial.legendre.leggauss(tail)
    t = .5*(1+g)
    x0 = e[1]*t**5
    w0 = 2.5*e[1]*t**4*w
    g,w = np.polynomial.legendre.leggauss(n)
    x = e[1:-1,None] + np.diff(e[1:])[:,None]*(1+g)*.5
    w = np.diff(e[1:])[:,None]*w*.5
    x = np.r_[x0,x.ravel()]
    w = np.r_[w0,w.ravel()]
    x = np.r_[x,1-x[::-1]]
    w = np.r_[w,w[::-1]]
    if np.diff(x).min()<=0 or abs(w.sum()-1)>1e-13:
        raise ArithmeticError("mesh")
    return x,w


class LogMap:
    """log(F(x)) from nodal logs and prescribed exponent b below x0."""
    def __init__(self,r,x,b):
        idx = np.clip(np.searchsorted(r,x)-1,0,len(r)-2)
        self.i = idx.astype("int32")
        self.w = np.log(np.maximum(x,r[0])/r[idx])/np.log(r[idx+1]/r[idx])
        self.bias = b*np.maximum(0.,np.log(r[0]/x))
        self.size = len(r)

    def value(self,l):
        return np.exp(l[self.i] + np.diff(l)[self.i]*self.w + self.bias)

    def back(self,v):
        t = v*self.w
        return (np.bincount(self.i,weights=v-t,minlength=self.size)
                + np.bincount(self.i+1,weights=t,minlength=self.size))


class GMap:
    """Rows are G(d,upper)-G(d,lower), possibly negative.
    Integrate in q=(t(t+d))**(1-b)/(1-b) over piecewise slope panels.
    """
    def __init__(self,r,d,lower,upper,b,n):
        self.size = len(d)
        left,right = np.minimum(lower,upper),np.maximum(lower,upper)
        cut = np.sort(np.column_stack((left,right,np.broadcast_to(r,(len(d),len(r))),r-d[:,None])),axis=1)
        j,i = np.nonzero((cut[:,:-1] >= left[:,None]) &
                         (cut[:,1:] <= right[:,None]) & (np.diff(cut)>1e-16))
        z = d[j,None]
        a = cut[j,i,None]
        c = cut[j,i+1,None]
        g,w = np.polynomial.legendre.leggauss(n)
        q = 1-b
        u = (a*(a+z))**q
        v = (c*(c+z))**q
        p = ((u+v)*.5 + (v-u)*.5*g)**(1/q)
        t = p/(np.sqrt(p+(z*.5)**2)+z*.5)
        weights = (.5/q)*w*(v-u)*np.sign(upper[j]-lower[j])[:,None]*p**b
        self.row = np.repeat(j,n).astype("int32")
        self.c = weights.ravel()
        self.a = LogMap(r,t.ravel(),b)
        self.b = LogMap(r,(t+z).ravel(),b)

    def value(self,l):
        products = self.c*self.a.value(l)*self.b.value(l)
        g = np.bincount(self.row,weights=products,minlength=self.size)
        return g,products

    def back(self,v,products):
        u = v[self.row]*products
        return self.a.back(u)+self.b.back(u)


class Model:
    def __init__(self,cuts,b=B,n=2,tail=13,ng=3):
        self.b = b
        self.r = r = np.asarray(cuts)
        self.dr = np.diff(np.log(r))*b
        self.x,self.w = x,w = quadrature(r,n,tail)
        self.i,self.j = i,j = np.triu_indices(len(x),1)
        self.d = d = x[j]-x[i]
        self.ww = w[i]*w[j]
        self.f = LogMap(r,x,b)
        self.fd = LogMap(r,d,b)
        self.g = GMap(r,np.r_[d,x[::-1]],np.r_[x[i],np.zeros(len(x))],np.r_[x[::-1][j],x],b,ng)
        # Correct the singular contribution of x<r[0] using its exact moment.
        mask = x<r[0]
        self.J = r[0]/(1-4*b)-w[mask]@(r[0]/x[mask])**(4*b)

    def pair(self,c,sign=1):
        n = len(self.x)
        return np.bincount(self.i,c,minlength=n)+sign*np.bincount(self.j,c,minlength=n)

    def evaluate(self,alpha,power=0.):
        """H/A**power and all derivatives with respect to alpha in [0,1]."""
        x,w,i,j,d = self.x,self.w,self.i,self.j,self.d
        l = np.r_[np.cumsum((self.dr*alpha)[::-1])[::-1],0.]
        f = self.f.value(l)
        fd = self.fd.value(l)
        P = f*f
        A = w@P
        J = self.J*np.exp(4*l[0])
        K = np.zeros((len(x),len(x)))
        K[i,j] = K[j,i] = fd**2
        M = (1-K)*w
        M[np.diag_indices(len(w))] += K@w
        z = np.linalg.solve(M,P-A)
        z1 = (1-A+(w*P)@z[::-1])/A
        g,products = self.g.value(l)
        T = g[len(i):]*f[::-1]*w
        I = T.sum()
        W = g[:len(i)]*self.ww*fd
        E = self.ww*d*fd*f[i]*f[j]
        y = 2*z-z[::-1]
        dz = z[i]-z[j]
        ev = E*(y[i]-y[j])
        wv = -W*dz**2
        tv = T*(z-z1-J/A**2)
        H = .5*w@(f*f[::-1])+ev.sum()+tv.sum()+wv.sum()

        # Reverse differentiation of the complete discretized functional.
        e = self.pair(E,-1)
        rz = T + 2*e-e[::-1] - 2*self.pair(W*dz,-1) - (I/A)*(w*P)[::-1]
        lam = np.linalg.solve(M.T,rz)
        p = lam+w*((I/A)*(1+z1-z[::-1])+2*I*J/A**3-lam.sum()-power*H/A)
        vx = w*f*f[::-1]+tv[::-1]+self.pair(ev)+2*P*p
        vd = ev+wv-2*fd**2*dz*(lam[i]*w[j]-lam[j]*w[i])
        vg = np.r_[-self.ww*fd*dz**2,w*f[::-1]*(z-z1-J/A**2)]
        dl = self.f.back(vx)+self.fd.back(vd)+self.g.back(vg,products)
        dl[0] -= 4*I*J/A**2
        return H/A**power,np.cumsum(dl[:-1])*self.dr/A**power


def mesh(m,low=1/48):
    """Uniform inner mesh with u* at a cell boundary."""
    left = np.linspace(low,U,m+1)
    right = np.linspace(U,1,round(m*(1-U)/(U-low))+1)
    return np.r_[left[:-1],right]


def target(r,u=U):
    return np.clip(np.log(u/r[:-1])/np.diff(np.log(r)),0,1)


if __name__=="__main__":
    from time import perf_counter
    for n in [1,2,3,4]:
        model = Model(mesh(8),n=n)
        a = target(model.r)
        t = perf_counter()
        y,g = model.evaluate(a)
        print(n,len(model.x),len(model.g.c),y,g,perf_counter()-t)
        a = np.random.default_rng(54).random(len(a))
        y,g = model.evaluate(a,2.)
        q = np.eye(len(a))
        h = 1e-5
        num = np.array([(model.evaluate(a+h*v,2.)[0]-model.evaluate(a-h*v,2.)[0])/(2*h) for v in q])
        print("grad err",np.max(np.abs(num-g)),flush=True)
