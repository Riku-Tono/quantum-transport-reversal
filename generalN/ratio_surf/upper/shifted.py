"""Same quadrature at b + 5*10^-11, with the original adjoint held fixed."""
from pathlib import Path
from importlib import util
import argparse
import quad as main
from quad import Q,R

def moved():
    spec=util.spec_from_file_location("moved_quad",main.__file__)
    z=util.module_from_spec(spec)
    spec.loader.exec_module(z)
    z.b0=main.b0+Q(5,10**11)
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
        return main.adjoint(t,r,main.point(t,r))
    z.adjoint=fixed_adjoint
    z.outer_step=R(Q(159,1000))
    z.inner_step=R(Q(200,1000))
    z.outer_n=1050
    z.inner_n=540
    return z

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part",type=int,choices=[0,1])
    parser.add_argument("--save",action="store_true")
    args=parser.parse_args()
    value=moved().evaluate(args.part,2,True)
    if args.save:
        Path(__file__).with_name(f"offset{args.part}.json").write_text(value+"\n",encoding="ascii")
