"""Recheck the improved one-breakpoint bracket using saved interval sums."""
from contextlib import redirect_stdout
from io import StringIO
from math import prod

import source
from source import HERE, PEAK, p, R, Q, require, tilt, Ad, r0
import anchor
import errors
import verify_peak as prior
import curve
import certify
from sizes import deficit

b, s, v, A, C = p.b, p.s, p.u, p.A, p.C
c = R("1.09")


def show(label, y):
    print(label, y.lower().str(39), y.upper().str(39), flush=True)


def read_record(path, model, header=None):
    lines = path.read_text("ascii").splitlines()
    require(lines.pop(0) == f"b {model.b0} u {model.u0}", path.name)
    if header is not None:
        require(lines.pop(0) == header, "integration grid")
    record = {}
    for line in lines:
        key, value = line.split(" ", 1)
        require(key not in record, "duplicate field")
        record[key] = R(value)
    return record


def norm(squares, inner, outer):
    return ((squares.abs_upper().sqrt()+inner)**2+outer).sqrt()


def nominal(weights):
    # Keep the old profile, its primal sum, and both adjoint corrections.
    with redirect_stdout(StringIO()):
        prior.check()
        d2, B, T, E, W, mass, X2, old_pair = prior.totals()
        old_eta, old_eps = certify.eta0()
        D2, Bd, Td, Ed, Wd, shift, X2d, lamDot, *_ = prior.combine()
        old_h = prior.corrected()
        old_g = prior.tilt()
    I = mass + R(0, R("8.4e-33"))
    M = shift + R(0, R("4.4e-20"))
    require(source.I.contains(I) and source.M.contains(M), "I and derivative inputs")
    gamma = M/I
    require(0 < gamma < R(".08") and abs(p.I0-I) < R("1e-23") and abs(r0) < R(".5"), "mass")
    base_w, pair_w, tilt_w, _ = weights
    V1 = p.endpoint() + R(0, R("5.6e-29"))
    D1 = tilt.endpoint() + R(0, R("8.2e-19"))
    eps = norm(d2, R("5.6e-28"), R("8.4e-33"))
    epsd = norm(D2, 5*R("4.4e-19"), R("2.2e-33"))
    require(eps < R("1.775e-15") and epsd < R("6.2e-15"), "primal and derivative residuals")
    eta_old = old_eta+20000*(certify.quad.b-b)+16*(eps+old_eps)
    require(eta_old < R("4.525e-8"), "old dual")
    raw = read_record(PEAK/"residual.txt", p)
    require(raw["I"].contains(I), "mass used in residual")
    eta = norm(raw["S"], 5*(1+3*C+2)*R("1.6e-14"), R("8.5e-35"))
    eta += abs(I-p.I0)/A*(p.M4.sqrt()+2/(1-2*s).sqrt())
    require(eta < R("5.3e-13"), "new dual")
    print("residual norms", eps.str(9), epsd.str(9), eta.str(9), eta_old.str(9))
    pair = read_record(PEAK/"pairing.txt", p)["corr"]
    h_quad = (R("1.9e-28")+base_w*R("7.8e-30")+113*R("8.4e-33")
              + R("3.1e-28")+pair_w*R("6.9e-30"))
    h_var = eps*(eta+eps*C/p.q)/p.C2
    h = B+T+E-W-mass*(1/(1-2*s)-X2)/A**2+I*V1/A-pair+R(0, h_quad+h_var)
    print("value errors", h_quad.str(10), h_var.str(10))
    require(old_h.contains(h), "old value enclosure")
    show("H at v", h)

    # Residual of the differentiated adjoint equation, with a scalar multiple
    # of the adjoint used as its derivative.
    squares = read_record(HERE/"source.txt", p, "outer 448 0.195 inner 210 0.27")["S"]
    chi = norm(squares, 5*(3*C+2+1)*R("1.8e-9"), R("9.2e-10"))
    chi += abs(r0*(I-p.I0)/A)*3/(1-2*s).sqrt()
    chi += R("1.18")*(eta+eta_old)/c**2
    require(chi < R(".744"), ("adjoint source", chi))
    print("corrected source norm", chi.str(12))
    X = eps/c**2
    Y = (epsd+R("1.18")*X)/c**2
    err = (chi + gamma*eta_old)*X + eta_old*Y + 2*R(".94")*c**2*X*(X+Y)
    qd = (tilt_w*R("4.4e-19")+R("4.3e-20")+114*R("4.4e-20")+R("1e-24"))
    ht = Bd+Td+Ed-Wd-shift*(1/(1-2*s)-X2d)/A**2-lamDot
    ht += (I*D1+(M-r0*I)*V1)/A-gamma*old_pair
    g = -b/v*(ht+R(0, err+qd))
    require(old_g.contains(g), "old derivative enclosure")
    print("derivative errors before factor b/v", qd.str(10), err.str(10))
    show("H_u at v", g)
    return h, g, I


def new_point(weight):
    z = anchor.setup().p
    data = read_record(HERE/"anchor.txt", z, "outer 895 0.142 inner 430 0.211")
    eps, d = (norm(data[key], 5*R("7.4e-18"), R("7.7e-36")) for key in ("V2", "D2"))
    I, Id = (data[key]+R(0, R("2e-33")) for key in ("I", "Id"))
    V1, D1 = (data[key]+R(0, R("7.4e-18")) for key in ("V1", "D1"))
    require(0 < I < R("1.5") and 0 < Id < 2*I and abs(z.r0) < R(".5"), "anchor mass")
    require(c < z.C < R("1.1") and z.M4-z.A**2 < R("3.05")**2, "anchor constants")
    ht = data["B"]+data["T"]+data["E"]-data["W"]
    ht += (I*D1+(Id+z.r0*I)*V1)/z.A - (Id+2*z.r0*I)*(1/(1-2*s)-data["X2"])/z.A**2
    X = eps/c**2
    Y = (d+R("1.18")*X)/c**2
    require(X < R("1e-12") and Y < R("1e-12"), "trial accuracy")
    # The endpoint-corrected formula, without dual correction at this point.
    U, Z, D = R(".94"), R("2.81"), R("4.11")
    l = R("6.5")+I*R("3.05")/z.A
    ld = 13 + I*(R("2.5")*R("3.05")+R("1.4"))/z.A
    err = (ld + 2*U*c*(2*Z+D))*X + (l+2*U*c*Z)*Y+2*U*c**2*X*(X+Y)
    quad = R("1.8e-15") + weight*R("7.4e-18")
    g = -b/z.u*(ht+R(0, err+quad))
    print("anchor residuals", eps.str(9), d.str(9))
    print("anchor errors before factor b/u", quad.str(10), err.str(10))
    show("H_u at anchor", g)
    return z.u, g


def curvature(g, w, gw):
    # Interpolate H_u(b_*,u), using actual u and H_u (no rescaling).
    curve.analytic()
    data = curve.anchor()
    shift = R(0, 3740*R("2e-23"))
    g = g+shift
    nodes = [R(".66619")-v, w-v, R(2)/3-v]
    samples = [data[0]/10**6, gw+shift, data[-1]/10**6]
    t = R(0, R("1e-11"))
    # Subtract a linear trend before taking interval products.
    result = R(".96")
    for i, x in enumerate(nodes):
        y, z = [xx for k, xx in enumerate(nodes) if k != i]
        basis = ((t-y)*(t-z)+t*(2*t-y-z))/((x-y)*(x-z))
        result += ((samples[i]-g)/x-R(".96"))*basis
    radius = R(".08")
    factors = [t]+[t-x for x in nodes]
    w0 = prod(factors)
    dw = sum(prod(y for k, y in enumerate(factors) if k != j) for j in range(4))
    err = 15000*abs(dw)/radius**5+18000*abs(w0)/radius**6
    result += R(0, err)
    show("H_uu at b_* for |u-v| <= 1e-11", result)
    require(R(".95966") < result < R(".95972"), "new curvature")
    return result


def solve(h, g, cur):
    slope = prior.slope()
    g = g + R(0, 3740*R("2e-23"))
    where = v-g/cur
    loss = g*g/(2*cur)
    root = b+(h-loss)/slope
    require(abs(where-v) < R("1e-11"), "local range")
    show("u_*", where)
    show("loss H(b_*,v)", loss)
    show("beta(u_*)", root)
    show("beta(v)", b+h/slope)
    require(R(".66619729175654992") < where < R(".66619729175655111"), "sharp location")
    require(R(".229634852894990732049344004111") < root <
            R(".229634852894990732049344004181"), "sharp index")
    return where, loss, root


def outside_interval():
    # In addition to the bound on K, use normalized h(b_*,u) >= .04 (u-u_*)^2
    # from ../global. These constants work for the entire breakpoint family.
    require(1/R(".08") < 4**2 and 2/R(".54")**2 < 7 and 8/R(".08")**3 < 126**2,
            "normalized density and exponent derivatives")
    require(126 + 28*4 < 240 and 7+4*240+126*4+7*17 < 1600, "state derivatives")
    require(R(".67")**(-1) < 2 and R(".34").sqrt() > R(".5"), "raised power")
    upper = 10*(2+2*(2*17+8*4)+2*4**2) + 2*(2*1600+8*240) + 4*4*240
    require(upper < 16000 and R(".015")-R("7e-12") > R(".0149") and
            R(".04")*R(".0149")**2 - 16000*R("1e-25") > R("8e-6"), "outside K")
    print("PASS transfer from the all-position comparison to the five exponents off K")


def finite_windows(h, mass, where, loss, root):
    # The uniform H_b and H(b_*,u) bounds on K use stationarity.py.
    outside_interval()
    point = R(".6661972917565505", R("5e-16"))
    require(abs(point-where) < R("1.11e-15") and abs(v-where) < R("7e-12"), "witness interval")
    require(7962*180**2 > R("1e-23")*2**86, "small sizes with amplitude at least 180")
    q = 3800 * R("1e-25")
    require(q*R("7e-12")+q*q/(4*R(".34")) < R("8e-31"), "uniform loss")
    require(R(".63")*abs(point-where)**2+q*abs(point-v) < R("8e-31"), "witness loss")
    r0 = R("1e-10")
    require(R(".34")*r0 > q and R(".34")*r0**2-q*(r0+R("7e-12")) > R("1e-23"), "far")
    near = v + R(0, R("1.1e-10"))
    require(R(".66") < near < R(".67") and 3*R(".23")*R("1.1e-10")/R(".66") < R("1.2e-10"),
            "change in log mass")
    require((mass+27*R("2e-23"))*(R("1.2e-10").exp()-1)+27*R("2e-23") < R("2e-10"), "I")
    table = [
        ("0.2296348528949907320493440089", 1008, 1009),
        ("0.229634852894990732049344007", 1017, 1018),
        ("0.22963485289499073204934400585", 1026, 1027),
        ("0.22963485289499073204934400419", 1080, 1119),
        ("0.229634852894990732049344004181", 1083, 1169),
    ]
    for raw, small, large in table:
        exponent = R(raw)
        require(root < exponent and exponent-root < R("1e-25") and
                abs(exponent-b) < R("2e-23"), "exponent")
        old = h+(b-exponent)*prior.slope()
        require(old > R("1.9e-23"), "v positive")
        H = old-loss+R(0, R("8e-31"))
        require(-R("1e-23") < H < 0, "continuum sides")
        # For the lower bound take every index in [b_*, exponent].
        # H at exponent is a common lower bound; the positive finite
        # correction and the remainder must vary with the actual index.
        band = b+R(0, R("2e-23"))
        require(band.contains(root) and band.contains(exponent), "full range of exponents")
        power = 4*band
        Cx = near**(-band)
        Ax = Cx**2*(1-near+near/(1-2*band))
        require(Cx < R("1.1") and Ax < 2 and Cx**4*(1-near+near/(1-power)) < 16, "transfer")
        K = (mass + R(0, R("2e-10")))*deficit(power)/Ax**2
        alpha, beta = 1-power, R(".5")-band
        require(0 < alpha < beta and 3 < K < 4, "signed correction")

        def bound(k, sign):
            return H + K*R(2)**(-k*alpha) + sign*151000*R(2)**(-k*beta)

        low, high = bound(small, -1), bound(large, 1)
        print(raw, "positive to 2^", small, low.lower().str(10),
              "negative from 2^", large, high.upper().str(10))
        require(bound(86, -1) > 0 and low > 0 and high < 0, "finite signs")
    print("PASS refined location, critical exponent and five finite sign windows")


def main():
    errors.constants()
    weights = errors.weights()
    h, g, mass = nominal(weights)
    w, gw = new_point(weights[-1])
    cur = curvature(g, w, gw)
    where, loss, root = solve(h, g, cur)
    finite_windows(h, mass, where, loss, root)


if __name__ == "__main__":
    main()
