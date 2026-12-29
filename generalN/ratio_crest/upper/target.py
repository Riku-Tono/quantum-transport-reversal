"""Refined exponent and logistics for the same clipped shape; adjoint held fixed."""
from pathlib import Path
from importlib import util
import sys
base=Path(__file__).resolve().parent
previous=base.parents[1]/"ratio_surf"/"upper"
sys.path.insert(0,str(previous))
import quad
from quad import R,Q
def profile():
    spec=util.spec_from_file_location("fine_quad",quad.__file__)
    z=util.module_from_spec(spec)
    spec.loader.exec_module(z)
    z.b0=Q(22963485289499073204934,10**23)
    z.b=b=R(z.b0)
    z.s=2*b
    z.a=1-z.s
    z.q=q=1-b
    u=z.u
    z.C=C=u**(-b)
    z.C2=C2=C*C
    z.A=C2*(u/z.a+1-u)
    z.M4=C2*C2*(u/(1-2*z.s)+1-u)
    z.k1=1/q
    z.k2=2/(2-b)
    z.mult1=C*b/((2-b)*q)
    z.mult2=b*u*u/(2-b)
    z.mult3=b*u/q
    def fixed_adjoint(t,r,X):
        return quad.adjoint(t,r,quad.point(t,r))
    z.adjoint=fixed_adjoint
    z.outer_step=R(Q(122,1000))
    z.inner_step=R(Q(155,1000))
    z.outer_n=1805
    z.inner_n=900
    return z
parts=3
if __name__=="__main__":
    import argparse
    options=argparse.ArgumentParser(description=__doc__)
    options.add_argument("part",type=int,choices=range(parts))
    options.add_argument("--save",action="store_true")
    args=options.parse_args()
    value=profile().evaluate(args.part,parts,True)
    if args.save:
        (base/f"fine{args.part}.json").write_text(value+"\n",encoding="ascii")
