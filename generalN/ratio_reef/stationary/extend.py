"""Combine V/U > .041 with the first-interval estimate and recheck the envelope."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'.codex_math_dependencies'))
from flint import arb as A, ctx
ctx.prec=120

def need(ok):
    if not ok:
        raise ArithmeticError("initial interval")

def main():
    beta=A(".229634")
    r=A(1)/1024
    pmax=A(".044")
    loss=A(".02449")
    need(r**A(".54")/A(".54")<pmax)
    need(A("4.4")*r**A(".77")+A("3.4")*r<loss)
    gamma=1/(1-4*beta)-1/A(".54")
    need(gamma>(1+A(".852")+pmax)**2/A(".54"))
    need(A(".525")*(1+pmax)<2*(A(".5")-loss))
    peak=A(-100)
    for j in range(5000):
        x=A(j)/5000
        X=A(j+1)/5000
        p=pmax if j==0 else pmax.min(r/(A(".54")*x*x))
        u=A(1) if j==0 else A(1).min(r/(A(".041")*x**(1/beta)))
        k=A(".852").min(u*23/27*(1-x**(A(54)/23))+p)
        D=1+k+p
        I=A(".5")+A(".525")*k
        J=A(".65").min((1+k)/2)
        val=(-4*(I-loss)*gamma/D**2+6*J*X/A(".31")
             +(A(".16")+A("3.65")*k)*X**3/A(".77")
             +X**2*(4*I+A("4.72")*(p+k*(1-1/D)))/A(".54")+A(139)/32)
        peak=peak.max(val)
    print("5000 upper bounds, max",peak.str(13))
    need(peak<A("-.02"))
    print("PASS every nonconstant stationary profile at b* starts with a power beyond 1/1024")

    need(A(".229635")*2<A(79)/172)
    y=A(".229635")*(1/A(".045")).log()
    need(y<A(".71212"))
    print("PASS improved logarithmic bound",y.str(14))

if __name__=="__main__":
    main()
