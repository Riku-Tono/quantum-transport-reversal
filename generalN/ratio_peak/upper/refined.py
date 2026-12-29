"""Recompute the adjoint in the same basis at the refined exponent."""
from pathlib import Path
from importlib import util
import sys,json
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parents[1]/"ratio_crest"/"upper"))
from target import profile, quad, Q, R, previous
def refined():
    p=profile()
    la=json.loads((home/"dual.json").read_text("ascii"))
    if len(la)!=3 or not all(sum(map(abs,l))<23*10**16 and len(l)==97 and all(type(x) is int for x in l) for l in la):
        raise ValueError("adjoint")
    p.adjcoefs=list(map(p.make_adjoint,la))
    p.I0=R(Q(1098951342678496402107562,10**24))
    p.J0=p.C2*((1-p.u*p.u)/2+p.u*p.u/(2-p.s))
    # Recover the original function with globals of the new profile.
    from types import FunctionType
    p.adjoint=FunctionType(quad.adjoint.__code__,vars(p))
    return p
p=refined()
def residual():
    spec=util.spec_from_file_location("dual_integral",previous/"adjoint.py")
    ad=util.module_from_spec(spec)
    spec.loader.exec_module(ad)
    for name in ("G1","Gx","point","adjoint","degree","build_dist","width","A","I0","s","C2",
                 "b0","u0","inner_n","outer_n","outer_step"):
        setattr(ad,name,getattr(p,name))
    ad.approx_n=882
    ad.approx_step=R(Q(13,100))
    ad.sub_n=371
    ad.sub_step=R(Q(205,1000))
    return ad
if __name__=="__main__":
    ad=residual()
    txt=ad.evaluate(True)
    print(txt)
    if "--save" in sys.argv:
        (home/"residual.txt").write_text(txt,encoding="ascii")
