from pathlib import Path
import sys,json
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parents[1]/"ratio_wave"/"variation"))
import switch as m
from switch import np
def fit():
    m.b=.22963485289499074
    m.u=.66619729175
    m.s=2*m.b
    m.a=1-m.s
    m.q=1-m.b
    m.C=m.u**(-m.b)
    m.A=m.C**2*(1-m.u+m.u/m.a)
    m.D=np.array([1-m.u,2*m.u-1,1-m.u])
    m.L=np.array([0,1-m.u,m.u])
    m.j0=m.C**2*((1-m.u*m.u)/2+m.u*m.u/(2-m.s))
    m.I=m.mass()
    m.cv=np.array(json.loads((home.parents[1]/"ratio_surf"/"upper"/"trial.json").read_text("ascii")))/1e18
    old_basis=m.basis
    def basis(t,r,adj=False):
        return old_basis(t,r,adj=True) if adj else old_basis(t,r,power=14,count=7)
    m.basis=basis
    old_lstsq=np.linalg.lstsq
    def weighted(X,rhs,rcond):
        t,r,w=m.grid(104,.207)
        W=np.concatenate([di*w for di in m.D])**.32
        return old_lstsq(X*W[:,None],rhs*W,rcond=1e-14)
    np.linalg.lstsq=weighted
    cf=m.fit(104,.207,400,.206)
    print("coefficient norms",np.abs(cf).sum(axis=1))
    return np.rint(cf*1e16).astype('int64').tolist()
if __name__=="__main__":
    a=fit()
    if "--save" in sys.argv:
        (home/"dual.json").write_text(json.dumps(a)+"\n",encoding="ascii")
