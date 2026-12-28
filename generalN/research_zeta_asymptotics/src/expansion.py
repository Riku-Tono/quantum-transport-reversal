"""Independent continuum and zeta implementation, with Arb enclosures."""
from pathlib import Path
import sys
from runpy import run_path

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE.parents[1] / ".codex_math_dependencies"))
from flint import arb as A, ctx, fmpq as Q

# The continuum residual certificate and finite lattice share no solver.
core = run_path(str(BASE.parent / "beta_positivity" / "root" / "certify.py"))
BETAS = ["0.1", "0.2", "0.22", "0.2298", "0.22980327732852945", "0.2298033", "0.23"]


def rational(s):
    return Q(int(s.replace(".","")),10**len(s.split(".")[1]))


def third_bracket(b, level=4):
    """Analytic bracket S of A3 from the endpoint and regular terms."""
    beta, fit, edge = core["beta"], core["fit"], core["edge"]
    assemble, mon, conv = core["assemble"], core["mon"], core["conv"]
    s, r, t = 2*b, 1-2*b, 1-b
    scale = A(1/r)
    B = beta(t+1,t)
    w0 = B/A(t)
    f = fit(s,level,level)
    f1 = sum(c for c,p,q in f if q==0)
    R1 = sum(c*(A(1/r if q==0 else 0)-beta(1+p,1+q-s)) for c,p,q in f) - A(s)
    h0 = -sum(c*beta(p+1-s,q+1) for c,p,q in f)-1
    W0z = -scale/A(t)*sum(c*beta(p+t,q+t+1) for c,p,q in f)
    F1 = w0*f1 - sum(c*beta(p+t+1,q+t) for c,p,q in f)/A(t)
    F3, R2 = A(0), A(0)
    for side in (0,1):
        def w(p,q=0):
            return mon(*edge(side,p,q))
        def T(p,q,sigma):
            return conv(*edge(side,p,q),sigma)
        phi = assemble(f,w)
        rho = assemble(f,lambda p,q:w(q,p))
        err = ((w(r)+w(0,r))*scale*phi - assemble(f,lambda p,q:T(p,q,s))
               - w(0) + A(r)*w(-s))
        R2 += (err*err).int()
        F3 += (w(-b)*(2*phi-rho)*(w(1)*T(-b,0,b) - T(t,0,b))).int()
    eps = abs(R2).abs_upper().sqrt()
    inv_d = 1/A(1-2*s).sqrt()
    h = scale.sqrt()/A(t)
    d1 = A(r)*(abs(R1)+eps*inv_d)*w0 + eps*h
    d3 = 3*eps*h
    enderr = eps*(w0*inv_d + scale*h)
    value = B + scale*(F1+F3) + 2*(w0*h0-W0z)
    radius = scale*(d1+d3) + 2*enderr
    return value+A(0,radius)


def third_term(b):
    return -2*A(2*b).zeta()*A(1-2*b)**3*third_bracket(b)


def coefficients(b, dps=110):
    ctx.dps = dps
    if not isinstance(b,Q) or not 0 < b < Q(1,4):
        raise ValueError("requires a positive rational beta < 1/4")
    # At rational resonances take a nearby nonresonant point and use
    # the previous disk bound |K|<1200, radius .01, to account for the shift.
    if b in (Q(1,10),Q(1,5)):
        shift = Q(1,10**20)
        ctx.dps = max(dps, 180)
    else:
        shift = Q(0)
    core["expand"].cache_clear()
    core["certify"].__globals__["N"] = 2*ctx.dps
    K = core["certify"](b+shift,4,4) + A(0,A(120000*shift))
    x = A(b)
    B = (2-x).gamma()*(1-x).gamma()/(3-2*x).gamma()
    C1 = -2*(1-2*x)**4*B/(1-x)*(4*x).zeta()
    C2 = 2*(1-2*x)**3/(1-x)*(3*x).zeta()
    # For shifted cases use |S|<1000 on the same circles.
    C3 = -2*A(2*b).zeta()*A(1-2*b)**3*(third_bracket(b+shift)+A(0,A(10**5*shift)))
    return K, C1, C2, C3


def expansion(n,b,coeffs):
    K, a1,a2,a3 = coeffs
    z = A(n)
    x = A(b)
    return K, a1*z**(4*x-1), a2*z**(3*x-1), a3*z**(2*x-1)


if __name__ == "__main__":
    for s in BETAS:
        print(s, *(v.str(18) for v in coefficients(rational(s))))
