"""Smaller adjoint residual cap at the original exponent."""
from target import base,quad,R,Q
import adjoint
adjoint.approx_n=750
adjoint.approx_step=R(Q(145,1000))
adjoint.sub_n=346
adjoint.sub_step=R(Q(207,1000))
if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save",action="store_true")
    args=parser.parse_args()
    value=adjoint.evaluate(True)
    print(value)
    if args.save:
        (base/"dual.txt").write_text(value,encoding="ascii")
