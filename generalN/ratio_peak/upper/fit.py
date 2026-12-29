from pathlib import Path
import sys, json
home=Path(__file__).resolve().parent
src=home.parents[1]/"ratio_wave"/"variation"
sys.path.insert(0,str(src))
from trial import Clip, grid, np
def fit(b,u,n=100,q=.22,nh=420,qh=.19):
    p = Clip(b,u,14,4,7)
    a,s,C,A = p.a,p.s,p.C,p.A
    L,D = p.L,p.D
    Ad=2*C*(1-u)
    X,rhs,w = p.matrix(n,q,nh,qh)
    def solve(rhs):
        coef = np.linalg.lstsq(w[:,None]**.25*X,w**.25*rhs,rcond=3e-15)[0]
        print("estimated residual:",(w@(X@coef-rhs)**2)**.5)
        co = np.rint(coef.reshape(3,-1)*1e18).astype('int64')
        print("coefficient norms:",np.abs(co/1e18).sum(axis=1))
        return co
    base=np.array(json.loads((home.parents[1]/"ratio_surf"/"upper"/"trial.json").read_text("ascii")))
    v=base/1e18
    z,r,_=grid(n,q)
    t,hv,wt=grid(nh,qh)
    for i in range(3):
        for l,(x,c) in enumerate(zip(z,r)):
            row=i*len(z)+l
            dd=Ad*([c,0,x][i])
            rhs[row]=(i==2)*2*C-Ad-dd*(v[i]@p.basis(x,c))
            if i==0:
                xp=D[0]*x
                rhs[row]+=(xp**a/a-C*xp)*xp**(-s)*Ad/A**2+2*C*xp**a/A
            for j in range(3):
                for S in [1,-1]:
                    if S==1:y,cy,dt,wt1=x+c*t,c*hv,c*t,c*wt
                    else:y,cy,dt,wt1=x*hv,c+x*t,x*t,x*wt
                    dist=D[i]*dt if i==j else (
                        D[i]*c+D[j]*y+(D[1] if j-i==2 else 0) if i<j else
                        D[i]*x+D[j]*cy+(D[1] if i-j==2 else 0))
                    ww=np.minimum(dist,u)**(-s)*wt1*D[j]
                    if j==0:rhs[row]-=ww@(D[0]*y)**(-s)*Ad/A**2
                    if (j-i)*S==2:
                        rhs[row]+=2*ww@(v[j]@p.basis(y,cy)+(D[0]*y)**(-s)/A*(j==0))
    return solve(rhs).tolist()


if __name__=="__main__":
    a=fit(.22963485289499074,.66619729175)
    if "--save" in sys.argv:
        (home/"tangent.json").write_text(json.dumps(a)+"\n",encoding="ascii")
    print(json.dumps(a))
