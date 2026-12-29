"""Check elementary moment envelopes and the scale-to-log conversion."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'.codex_math_dependencies'))
from flint import arb as R,ctx
ctx.prec=130

def need(ok):
    if not ok:
        raise ArithmeticError("scale certificate")

def envelope(theta,u):
    s=R('.46')
    D=1600*theta*u
    P=D**s
    need(P>4)
    return (16*R(4)**(-1/s)*(1/(1-2*s)-2/(1-s)+1)
            -(1-theta)/D*(P**2*(1/(1-2*s)-1)-8*P*(1/(1-s)-1)))

def main():
    for t,u,cap in [('.031','1','.346'),('.041','.5','.349'),('.041','1','.489')]:
        y=envelope(R(t),R(u))
        need(y<R(cap))
        print('theta =',t,'upper u =',u,'envelope',y.str(14))
    x=R('.229635')*(1/R('.041')).log()
    need(x<R('.7335'))
    print('PASS log scale bound',x.str(14),'< 0.7335')
    print('For the terminal comparison on 1/2 <= u <= 1 also run far.cpp.')

if __name__=='__main__':
    main()
