"""Critical constants. Read the bracket proved by certify.py as a lemma."""
from pathlib import Path
from runpy import run_path

# Load the pointwise residual evaluator without rerunning its panel checks.
core = run_path(str(Path(__file__).with_name("certify.py")))
A, Q = core["A"], core["Q"]
beta, certify = core["beta"], core["certify"]


def enclose(label, x, lo, hi):
    if not A(lo) < x < A(hi):
        raise ArithmeticError(f"{label} outside promised interval: {x}")
    print(f"{lo} < {label} < {hi}")


def z_series(u):
    """Sum the defining positive series using a corrected trapezoidal tail."""
    m = 1024
    x = A(m)
    finite = x**(1-u)/(1-u) - sum(A(j)**(-u) for j in range(1,m+1))
    tail = x**(-u)/2 - u*x**(-u-1)/12
    bound = u*(u+1)*(u+2)*x**(-u-3)/384
    return finite + tail + A(0).union(bound)


def slope(b, width):
    # Cauchy bound |K| < 1200 on the circles of radius 0.015
    # centered at any point in the root bracket.
    r, h = Q(15,1000), Q(1,10**8)
    if b + width + r > Q(245,1000) or b-r < 0:
        raise ArithmeticError("Cauchy circle outside domain")
    diff = (certify(b+h,4,4)-certify(b-h,4,4))/A(2*h)
    v = (h/r)**2
    error = 1200/r * v/(1-v) + 2400*width/r**2
    return diff + A(0,A(error))


def main():
    core["ctx"].dps = 95
    b = Q(2298032773285294,10**16)
    width = Q(1,10**16)
    root = A(b).union(A(b+width))
    u, t = 4*root, 1-root
    coeff = 2*(1-2*root)**4 * beta(t+1,t)/t * z_series(u)
    deriv = slope(b,width)
    enclose("C_*", coeff, "2.117515282630", "2.117515282631")
    enclose("gamma", 1/(1-u), "12.378245919727", "12.378245919728")
    enclose("K'(beta_*)", deriv, "-84.4063100", "-84.4063096")
    enclose("C_*/(-K')", -coeff/deriv, "0.02508716808", "0.02508716814")
    print("PASS")


if __name__ == "__main__":
    main()
