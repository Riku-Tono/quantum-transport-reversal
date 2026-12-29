"""Bounds for the strip integrals, omitted tails and propagation of inner errors."""
import json
from source import HERE, PEAK, p, R, Q, require, tilt
from certify import bound
from refined import residual
import anchor

SURF = PEAK.parents[1]/"ratio_surf"/"upper"
b, s = p.b, p.s


def tables():
    def coefficient_test(path, count, step, scale, cap):
        data = json.loads(path.read_text("ascii"))
        for block in ([data] if len(data) == 3 else data):
            require(len(block) == 3, "pieces")
            for row in block:
                size = count + (14 if count == 13 else 8)*step
                require(len(row) == size and all(type(n) is int for n in row), "shape")
                require(sum(map(abs, row)) < cap*scale, "real coefficients")
                power = [j if j < count else (j-count)%step+2 for j in range(size)]
                total = sum(abs(n)*Q(3, 2)**e for n, e in zip(row, power))
                require(total < 100*scale, "complex coefficients")
    coefficient_test(SURF/"trial.json", 15, 7, 10**18, 10)
    coefficient_test(PEAK/"tangent.json", 15, 7, 10**18, 12)
    coefficient_test(HERE/"anchor.json", 15, 7, 10**18, 12)
    coefficient_test(SURF/"adj.json", 13, 6, 10**16, 23)
    coefficient_test(PEAK/"dual.json", 13, 6, 10**16, 23)
    require(R("2.4").sin()*3 > 2 and 3*R("1.2").cos() > 1, "logistic")
    require(0 < 2*p.a-1 < 4*p.a-1 < 2 and 0 < 1-3*b < 2-5*b < 2, "powers")
    require(Q(3, 2)**2*2*2 < 20, "singular coefficient allowance")
    require(3*2*3*120*19 < 42000 and 3*2*120*38 < 28000, "K")
    require(3*500*120*(4+8) < 2200000, "U")
    require(42000 + (24+3)*120 + 100 < 60000, "residual")
    require(9*60000**2 < 5*10**10 and 9*120*60000*4 < 10**9, "residual strip")
    require(9*3*120*2200000*13 + 10**11 < 10**13, "H strip")
    require(9*3*10**6 < 4*10**7, "inner strip")
    require(9*(6*10**6)**2*26 < 10**16, "dual strip")
    require(9*(16*10**6)**2*26 < 10**17, "source strip")
    require(6*2*11*4 < 600 and 6*2*13*4*3 < 2000, "inner tails")
    require(6*R("1.21")*26*6 < 1500, "dual tail")
    require(2*2000 + 600 < 5000, "combined tail")
    require(6*R("1.21")*26*6*2 < 5000, "derivative of L tail")
    require(R(".33")**(-s) < 2 and R(".33")**(-3*b) < R("2.2"), "local distance")
    require((-R("0.142")*895).exp() < R("1e-54"), "tail width")
    mu = R("1e-54")
    require(R(1)/R("1.8")+13*mu**s < R(".56"), "singular trial")
    require(2*R(".56")+13*mu**s < R("1.13"), "reflected trial")
    require(2*R("1.13") + 10**5*mu**b < 3, "base tail")
    require(3*2*R("1.13") + 10**5*mu**b < 8, "tangent tail")
    require(2*R("1.1")/R("1.8")**2 + 23*mu**s + 2*mu**b < 1, "pair tail")
    print("PASS coefficient tables, strip bounds and end estimates")


def constants():
    tables()
    ad = residual()
    tests = [
        ("base inner", 4*10**7, 600, s, p.inner_step, p.inner_n, "7.8e-30"),
        ("base H", 10**13, 8, 3*b, p.outer_step, p.outer_n, "1.9e-28"),
        ("pair inner", 4*10**7, 600, s, ".157", 890, "6.9e-30"),
        ("pair outer", 10**9, 1500, s, ".143", 940, "3.1e-28"),
        ("dual inner", 4*10**7, 1500, s, ad.sub_step, ad.sub_n, "1.6e-14"),
        ("dual square", 10**16, 10**8, 0, ad.approx_step, ad.approx_n, "8.5e-35"),
        ("tilt inner", 4*10**7, 2000, s, ".202", 475, "4.4e-19"),
        ("tilt H", 10**13, 20, 3*b, ".15", 1075, "4.3e-20"),
        ("tilt square", 5*10**10, 10**7, 0, ".15", 1075, "2.2e-33"),
        ("source inner", 4*10**7, 5000, s, ".27", 210, "1.8e-9"),
        ("source square", 10**17, 4*10**10, s, ".195", 448, "9.2e-10"),
        ("anchor inner", 4*10**7, 2000, s, ".211", 430, "7.4e-18"),
        ("anchor H", 10**13, 20, 3*b, ".142", 895, "1.8e-15"),
        ("anchor square", 5*10**10, 10**7, 0, ".142", 895, "7.7e-36"),
        ("anchor mass", 10**13, 10**5, b, ".142", 895, "2e-33"),
    ]
    for name, size, amplitude, exponent, step, n, limit in tests:
        result = bound(size, amplitude, exponent, R(step), n)
        require(result < R(limit), (name, result, limit))
        print(name, result.str(10))


def weights():
    # Actual weighted absolute sums at the outer nodes. Each term in these
    # sums multiplies the uniform bound on a separate inner quadrature error.
    def sum_abs(obj, nodes, mode):
        total = moment = R(0)
        for t, r, wt in obj.p.mesh(*nodes):
            X = obj.point(t, r)
            if mode in ("tilt", "pair"):
                lam = obj.p.adjoint(t, r, X)
            for i, width in enumerate(obj.p.width):
                x, y, F = X[0][i], X[1][i], X[2][i]
                v, rv = abs(X[4][i]), abs(X[5][i])
                lead = x**(-s)
                moment += wt*width*(lead**2 + y**(-2*s))
                if mode == "pair":
                    val = abs(lam[i])*lead
                elif mode == "base":
                    val = lead*v + F*(2*v+rv)
                else:
                    w, rw = abs(X[8][i]), abs(X[9][i])
                    val = lead*(2*w+v) + F*((1+(i == 2))*(2*v+rv)+2*w+rw)
                    if mode == "tilt":
                        val += abs(lam[i])*lead
                total += wt*width*val
        print(mode, "weight", total.str(12), "two moments", moment.str(10))
        require(moment < 25, "two moments")
        return total.abs_upper()
    x = anchor.setup()
    require(x.p.b0 == p.b0 and x.p.u0 == Q(66619734175, 10**11) and R("1.8") < x.p.A < 2,
            "anchor geometry")
    base = sum_abs(tilt, (p.outer_n, p.outer_step), "base")
    pair = sum_abs(tilt_like(p), (940, R(Q(143, 1000))), "pair")
    tangent = sum_abs(tilt, (1075, R(Q(15, 100))), "tilt")
    extra = sum_abs(x, anchor.OUTER, "anchor")
    ad = residual()
    for n, step in ((ad.approx_n, ad.approx_step), (448, R(Q(195, 1000)))):
        moment = sum(w*wt*((left+w*t)**(-2*s) + (right+w*r)**(-2*s))
                     for t, r, wt in p.mesh(n, step)
                     for w, left, right in zip(p.width, (0, p.l, p.u), (p.u, p.l, 0)))
        require(moment < 25, "density moments")
    return base, pair, tangent, extra


def tilt_like(module):
    from types import SimpleNamespace
    return SimpleNamespace(p=module, point=module.point)


if __name__ == "__main__":
    constants()
    weights()
