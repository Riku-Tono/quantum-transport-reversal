"""Extend the one-breakpoint stationarity exclusion at b_* with eight probes."""
from math import prod
import wide
import branch_tide
from certify_tide import R, Q, require, v, b, s, read_record, show, curve, certify


def constants():
    curve.analytic()
    require(R(".65") < v - R(wide.RADIUS) < v + R(wide.RADIUS) < R(".682"), "probe interval")
    require(R(".65")**(-b) < R("1.11"), "C")
    require(R(".682")**(-s)*(1+s*R(".65")/(1-s)) > R("1.75"), "A")
    require(R("1.11")**4*(R(".35")+R(".682")/(1-2*s)) < 14, "M4")
    require(R(".35")*4*R("1.11")**4 < R("1.5")**2, "dot P")
    require(R("1.11")**3/R(".77") < 2 and R(".73")**2 < 1-s, "linear and quadratic bounds")
    require((1-R(".682")) > R(".30") and 2*R(".65")-1 > R(".299"), "widths")
    require(3*2*3*220*19 < 80000 and 3*500*220*12 < 4*10**6, "strip rows")
    require(9*4*10**6 < 10**8 and 9*100000**2 < 10**12, "strip residual")
    require(9*3*220*4*10**6*13 + 10**12 < 10**14, "strip derivative")
    require(6*2*21*4*3 < 5000, "inner tail")
    require((-R(".242")*255).exp() < R("1e-26"), "tail width")
    require(R(1)/R("1.75") + 21*R("1e-26")**s < R(".58"), "tail trial")
    require(3*2*R("1.2") + 2*10**5*R("1e-26")**b < 8, "leading tail")
    require(8*R(".30")**(-3*b) < 24, "local tail")
    for name, m, cap, exponent, h, n, limit in [
        ("inner", 10**8, 5000, s, ".327", 156, "4e-8"),
        ("residual", 10**12, 10**8, 0, ".242", 255, "1.8e-15"),
        ("H_t", 10**14, 24, 3*b, ".242", 255, "1.5e-6"),
        ("mass", 10**14, 10**5, b, ".242", 255, "2e-13")]:
        actual = certify.bound(m, cap, exponent, R(h), n)
        require(actual < R(limit), (name, actual))
        print(name, actual.str(10))
    print("PASS broad-grid coefficients and quadrature constants")


def derivative(i):
    z = wide.model(i).p
    data = read_record(wide.BASE/f"probe{i}.txt", z, "outer 255 0.242 inner 156 0.327")
    require(z.b0 == Q(22963485289499073204934, 10**23) and
            R(".65") < z.u < R(".682") and min(z.width) > R(".30"), "nodes")
    require(1 < z.C < R("1.11") and R("1.75") < z.A < 2 and z.M4 < 14, "geometry")
    moment = sum(w*wt*(left+w*t)**(-2*s) for t, r, wt in z.mesh(*wide.OUTER)
                 for w, left in zip(z.width, (0, z.l, z.u)))
    require(moment < 13, "true moment weight")
    delta = R("4e-8")
    e, d = (((data[key].abs_upper().sqrt()+4*delta)**2+R("1.8e-15")).sqrt()
            for key in ("V2", "D2"))
    g = d+2*e
    # Correct the two endpoint residuals before comparing the trial and exact solutions.
    I, Id = (data[key]+R(0, R("2e-13")) for key in ("I", "Id"))
    V1, D1 = (data[key]+R(0, delta) for key in ("V1", "D1"))
    ht = data["B"]+data["T"]+data["E"]-data["W"]
    ht += (I*D1+(Id+z.r0*I)*V1)/z.A - (Id+2*z.r0*I)*(1/(1-2*s)-data["X2"])/z.A**2
    e1 = 4*e/z.A
    g1 = (4*(g+2*e)+e1)/z.A
    require(2*z.C2*z.l < 1, "endpoint multiplier")
    variation = 2*((g1+3*e1)/R(".77")+4*(g+3*e)/R(".73")
                   +3*e*(8+e)+2*(g*(4+e)+10*e))
    quadrature = R("1.5e-6")+13*(3*21+R("1.11")*3*3*21)*delta
    result = -b/z.u*(ht+R(0, variation+quadrature))+R(0, R("2e-16"))
    print("probe", i, z.u.str(13), "H_u", result.str(10), "secant", (result/(z.u-v)).str(8))
    return result


def interpolate(results):
    # At the two central inputs only coarse consequences of certify_tide.py are needed.
    g0 = R(0, R("7e-12"))
    scale = R(wide.RADIUS)
    nodes = [R(Q(j, 10000)) for j in wide.SCALES] + [R(0)]
    vals = [(y-g0)/(x*scale) for x, y in zip(nodes, results)] + [R(".96", R(".01"))]
    coeffs = [(z-R(".96"))/prod(x-y for j, y in enumerate(nodes) if i != j)
              for i, (x, z) in enumerate(zip(nodes, vals))]
    radius = R(".065")
    remainder = 33000/radius**2*(scale/radius)**9
    require((R(".08")-radius-scale).contains(0), "disk")
    lo = R(100)
    hi = R(-100)
    count = 4000
    for j in range(count):
        t = R(Q(2*j+1-count, count), Q(1, count))
        d = [t-x for x in nodes]
        poly = R(".96") + sum(a*prod(w for k, w in enumerate(d) if k != i) for i, a in enumerate(coeffs))
        q = poly + R(0, remainder*abs(prod(d)))
        lo = min(lo, q.lower())
        hi = max(hi, q.upper())
    print("secant bounds on", count, "closed cells", lo.str(12), hi.str(12))
    require(lo > R(".83") and hi < R("1.095"), "uniform secants")
    shift = R("7e-12")/R("1e-5")
    require((R(".83")-shift)/(1+shift) > R(".829"), "low")
    require((R("1.095")+shift)/(1-shift) < R("1.1"), "high")
    require(3*b/R(".65") < R("1.1") and R(".65")**(3*b) > R(".73"), "normalization")
    require(R(".73")*(R(".829")-R("1.1")*R(".55")*R(".016")) > R(".59"), "signed derivative")
    print("PASS unique stationary breakpoint on [0.65119729175, 0.68119729175] at b_*")


if __name__ == "__main__":
    constants()
    interpolate([derivative(i) for i in range(len(wide.SCALES))])
    branch_tide.check()
