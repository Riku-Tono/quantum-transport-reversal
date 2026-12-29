"""Recompute narrow swaps with inner panels aligned to y, y-x and |x-y| kinks."""
from compare import Profile,B,U,np,csv,base


class Split:
    def __init__(self,breaks,n):
        knots = [0.,1.,.5,.00001,.0001,.001,.01,.05,.12,.24]
        # Preserve reflection in outer panels and both shifted copies of the kink.
        a = np.unique(np.round([*knots,*breaks],14))
        a = np.unique(np.round(np.r_[a,1-a],14))
        a[0],a[-1] = 0.,1.
        self.a = a
        self.breaks = np.array(breaks)
        self.n = n
        g,w = np.polynomial.legendre.leggauss(n)
        self.u = (1+g)/2
        self.bary = (-1.)**np.arange(n)*np.sqrt((1-g*g)*w)
        self.x = (a[:-1,None]+np.diff(a)[:,None]*self.u).ravel()
        self.w = (np.diff(a)[:,None]*w/2).ravel()
        self.K = len(self.x)
        if min(np.diff(a))<1e-12 or min(np.diff(self.x))<=0:
            raise ValueError("duplicate cells")

    def panels(self,start,end):
        x = self.x[start:end,None]
        a = self.a
        b = self.breaks
        edges = np.column_stack((np.broadcast_to(a,(end-start,len(a))),x,x-b,x+b))
        edges = np.sort(np.clip(edges,0,1),axis=1)
        j,k = np.nonzero(np.diff(edges)>1e-15)
        l,r = edges[j,k],edges[j,k+1]
        g,w = np.polynomial.legendre.leggauss(self.n+4)
        # Cubically grade both ends of every inner panel.
        t = .5*(1+g)
        y0 = t**3*(10-15*t+6*t**2)
        w0 = .5*w*30*t**2*(1-t)**2
        y = (l[:,None]+(r-l)[:,None]*y0).ravel()
        wt = ((r-l)[:,None]*w0).ravel()
        ix = np.repeat(j,len(t))
        d = np.abs(y-self.x[start+ix])
        if d.min()<=0 or y.min()<=0:
            raise ArithmeticError("collision")
        z = np.searchsorted(a,y).clip(min=1,max=len(a)-1)-1
        # Number t along the fixed panel. Evaluate cardinal polynomials.
        dist = ((y-a[z])/(a[z+1]-a[z]))[:,None]-self.u
        safe = np.where(dist==0,1.e-28,dist)
        weight = self.bary/safe
        weight /= weight.sum(axis=1,keepdims=True)
        idx = z[:,None]*self.n+np.arange(self.n)
        return ix,y,d,wt,idx,weight

    def value(self,F):
        x,w,n = self.x,self.w,self.K
        f = F.f(x)
        p = f*f
        Q = np.empty((n,n))
        v = np.empty(n)
        a = F.r
        e = 1-2*F.exp
        def primitive(t):
            return sum(c*c*(np.clip(t,l,r)**z-l**z)/z
                       for c,z,l,r in zip(F.c,e,a[:-1],a[1:]))
        m = primitive(x)+primitive(x[::-1])
        # z = P/A + v, constant shift chosen by mean(v)=0.
        for k in range(0,n,32):
            end = min(k+32,n)
            ix,y,d,wt,idx,W = self.panels(k,end)
            q = wt*F.f(d)**2
            Q[k:end] = np.bincount((ix[:,None]*n+idx).ravel(),(q[:,None]*W).ravel(),
                                  minlength=(end-k)*n).reshape(end-k,n)
            v[k:end] = np.bincount(ix,q*F.f(y)**2)
        sol = np.linalg.solve(np.diag(Q.sum(axis=1))-Q+w,
                              (v-(m-F.A)*p)/F.A-F.A)
        z = p/F.A+sol
        z1 = (1-F.A+(w*p)@z[::-1])/F.A
        B0 = .5*(w*f)@f[::-1]
        T = w*f[::-1]*F.G(x[::-1],x)
        J = np.empty(n)
        D = np.empty(n)
        # Integrate E and W on x<y with breakpoints in both y and d.
        for k in range(0,n,32):
            end = min(k+32,n)
            ix,y,d,wt,idx,W = self.panels(k,end)
            use = y>x[k+ix]
            ix,y,d,wt,idx,W = (arr[use] for arr in (ix,y,d,wt,idx,W))
            i = ix+k
            fy = F.f(y)
            fd = F.f(d)
            zy = fy**2/F.A + (W*sol[idx]).sum(axis=1)
            rz = F.f(1-y)**2/F.A + (W*sol[::-1][idx]).sum(axis=1)
            E = d*fd*f[i]*fy
            WW = fd*(F.G(d,1-y)-F.G(d,x[i]))
            J[k:end] = np.bincount(ix,wt*E*(2*(z[i]-zy)-z[::-1][i]+rz),minlength=end-k)
            D[k:end] = np.bincount(ix,wt*WW*(z[i]-zy)**2,minlength=end-k)
        # Leading entrance-side terms, respectively x^{-3b} and x^{-4b}.
        m = 2-2*F.exp
        j0 = (F.c**2/m)@(F.r[1:]**m-F.r[:-1]**m)
        return (B0+T@(z-z1)+w@(J-D)
                +2*j0/F.A*(F.mass(3)-w@(p*f))
                -T.sum()*(F.M4-w@(p*p))/F.A**2)


if __name__=="__main__":
    with (base/"split.csv").open("w",newline="",encoding="ascii") as f:
        out = csv.writer(f,lineterminator="\n")
        out.writerow(["width","order","ref","candidate","gap","gap_per_width_squared"])
        for width in [.01,.001,.0001,.00001]:
            cuts = [U-width,U,U+width]
            print("width",width,flush=True)
            for n in (8,12,16):
                model = Split(cuts,n)
                y = model.value(Profile(cuts,B))
                ref = model.value(Profile([U],B))
                print(n,ref,y-ref,(y-ref)/width**2,flush=True)
                if not np.isfinite(y+ref):
                    raise ArithmeticError("nonfinite")
                out.writerow([width,n,ref,y,y-ref,(y-ref)/width**2])
