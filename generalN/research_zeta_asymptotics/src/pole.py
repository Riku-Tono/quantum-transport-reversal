"""Sign of (1-4b)*K(b) on [.23,.25]. See 04_critical_sign.md."""
from pathlib import Path
from runpy import run_path
from math import cos, pi

base = Path(__file__).resolve().parents[2]
core = run_path(str(base / "beta_positivity/root/certify.py"))
A, Q, P, ctx = (core[k] for k in ("A", "Q", "P", "ctx"))


def D(b):
    t = 1 - b
    return 2*(1-2*b)**4*core["beta"](t+1, t)/A(t)


def check():
    ctx.dps = 100
    core["certify"].__globals__["N"] = 210
    m = 32
    ns = [Q(round(10**11*cos((2*j+1)*pi/(2*m))),10**11) for j in range(m)]
    if len(set(ns)) != m or max(map(abs, ns)) >= 1:
        raise ValueError("bad interpolation nodes")
    nodes = list(map(A,ns))
    interpolant = P()
    errors = []
    denominator = A(1)
    omega = P.from_roots(nodes)
    regular = A(0)
    for j, t in enumerate(ns):
        b = (24+t)/100
        value = A(1-4*b)*core["certify"](b, 4, 4)
        core["expand"].cache_clear()
        denominator *= A("2.5")-abs(A(t))
        coeff = 1/omega.derivative()(A(t))
        numer = P.from_roots(nodes[:j]+nodes[j+1:])
        regular += numer(A(1))*coeff*(value+D(b))/A(1-4*b)
        interpolant += numer*(coeff*value.mid())
        errors.append(value.rad()*abs(coeff))
        print(j+1, b, value.str(10),flush=True)

    rng = None
    cap = A(0)
    for i in range(-1024,1024):
        x = A(Q(i,1024)).union(A(Q(i+1,1024)))
        gaps = [abs(x-u) for u in nodes]
        def prod(items):
            v = A(1)
            for item in items:
                v *= item
            return v
        rem = 10**11 * A(5)/3 * prod(gaps) / denominator
        radius = rem + sum(r*prod(gaps[:j]+gaps[j+1:]) for j,r in enumerate(errors))
        cap = cap.union(radius)
        value = interpolant(x)+A(0,radius)
        rng = value if rng is None else rng.union(value)
    print("bounds", rng.lower().str(10), rng.upper().str(10))
    print("extra error <=", cap.upper().str(9))
    if not rng < A("-0.001"):
        raise ArithmeticError("negative enclosure failed")
    print("PASS (1-4b)*K < -1/1000 on [0.23,0.25] after removing the pole")
    rem = 10**11 * A(5)/3 * abs(omega(A(1))) / denominator
    regular += A(0,rem)
    const = regular - D(Q(1,4))*A.const_euler()
    if not (regular.rad() < A("0.0001") and const.rad() < A("0.0001")):
        raise ArithmeticError(("inconclusive regular part", regular, const))
    print("D(1/4)", D(Q(1,4)).str(20))
    print("R(1/4)", regular.str(15))
    print("R(1/4) - D(1/4)*EulerGamma", const.str(15))
    return regular, const


if __name__ == "__main__":
    check()
