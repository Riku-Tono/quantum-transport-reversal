"""Interior spot checks with unfolded triangles, rational coefficient sums and the original G."""
import json
import source
from source import R, Q, p, PEAK, HERE, tilt, require, GAMMA, I, r0, Ad
import anchor
import wide
import check as ref


def configure(m, data):
    for key in ("b", "s", "a", "q", "C", "A", "u", "width", "I0", "J0"):
        setattr(ref, key, getattr(m, key))
    ref.data = data[0]
    ref.la = json.loads((PEAK / "dual.json").read_text("ascii"))


def values(m, data, i, t, r):
    x = sum(m.width[:i]) + m.width[i]*t
    v = ref.value(x, i, t, r)
    try:
        ref.data = data[1]
        w = ref.value(x, i, t, r)
    finally:
        ref.data = data[0]
    if i == 0:
        w += (-2*m.C2*m.l/m.A - 1)*x**(-m.s)/m.A
    return x, v, w


def dot(z, t):
    return 2*ref.G(z, t)-ref.G(z, min(t, ref.u))-ref.G(z, min(t, max(R(0), ref.u-z)))


def rows(m, data, i, t, r, nodes, dual=False):
    x, v, w = values(m, data, i, t, r)
    F, G = ref.F, ref.G
    Z = Zd = J = Jd = U = Ud = Uw = L = R(0)
    for j, width in enumerate(m.width):
        for a, b, wt in nodes:
            for tj, jac in ((t+r*a, r), (t*b, t)):
                y, z, q = values(m, data, j, tj, 1-tj)
                d = abs(x-y)
                tail = int(d > m.u)
                scale = width*wt*jac*F(d)
                Z += scale*F(d)*z
                Zd += scale*F(d)*(q+2*tail*z)
                if dual and tail:
                    L += 2*scale*F(d)*ref.multiplier(y, j, tj, 1-tj)
                J += scale*(y-x)*F(y)
                Jd += scale*(y-x)*F(y)*(tail+int(y > m.u))
                lo = min(x, y)
                hi = 1-max(x, y)
                W = G(d, hi)-G(d, lo)
                Wd = tail*W + dot(d, hi)-dot(d, lo)
                U += scale*W*(v-z)
                Ud += scale*Wd*(v-z)
                Uw += scale*W*(w-q)
    return Z, Zd, J, Jd, U, Ud, Uw, L


def compare(result, reference, tol="1e-44"):
    require(result.overlaps(reference) and abs(result-reference)<R(tol), ("unfolded", result, reference))


def check_source(nodes, samples):
    data = [tilt.p.data, tilt.dot_data]
    configure(p, data)
    for t, r, _ in samples:
        point = tilt.point(t, r)
        front = source.row(t, r, point, nodes)
        back = source.row(r, t, tilt.point(r, t), nodes)
        for i in range(3):
            x, _, _ = values(p, data, i, t, r)
            y = 1-x
            _, _, j, jd, u, ud, uw, l = rows(p, data, i, t, r, nodes, True)
            _, _, j2, jd2, *_ = rows(p, data, 2-i, r, t, nodes)
            J = jd+(int(x > p.u)-GAMMA)*j
            U = ud-GAMMA*u+uw
            compare(front[0][i]+back[0][i+3], J, "1e-16")
            compare(front[1][i]+back[1][i+3], U, "1e-16")
            compare(front[2][i]+back[2][i+3], l)
            F, G = ref.F, ref.G
            T = F(y)*(dot(y, x)+(int(y > p.u)-GAMMA)*G(y, x))
            jr = jd2+(int(y > p.u)-GAMMA)*j2
            diag = 2*p.C2*(max(R(0), x-p.u)+max(R(0), y-p.u))
            s = T+2*F(x)*J-F(y)*jr-2*U+l-diag*ref.multiplier(x, i, t, r)
            s += (r0-2*int(y > p.u))*I*F(y)**2/p.A
            s -= r0*(I-p.I0)/p.A*(2*x**(-p.s)+y**(-p.s))
            compare(source.point_source(i, t, r, point, front, back), s, "1e-16")
    print("PASS", 3*len(samples), "unfolded derivative source rows including the corrected density")


def check_anchor(obj, data, nodes, samples):
    m = obj.p
    configure(m, data)
    obj.v1, obj.w1 = values(m, data, 2, R(1), R(0))[1:]
    for t, r, _ in samples:
        X = obj.point(t, r)
        front = obj.inner(t, r, X, nodes)
        back = obj.inner(r, t, obj.point(r, t), nodes)
        for i in range(3):
            target = rows(m, data, i, t, r, nodes)[:6]
            for f, g, exact in zip(front, back, target):
                compare(f[i]+g[i+3], exact)
            parts = anchor.outer(obj, i, t, r, (X, front), back)
            x, v, w = values(m, data, i, t, r)
            y = 1-x
            T = ref.F(y)*ref.G(y, x)
            Td = ref.F(y)*(dot(y, x)+int(y > m.u)*ref.G(y, x))
            compare(parts[3], Td*(v-obj.v1)+T*(w-obj.w1))
            compare(parts[6], T)
            compare(parts[7], Td)
    return 3*len(samples)


def main():
    nodes = list(p.mesh(5, R(".4")))
    samples = list(p.mesh(4, R(".5")))
    check_source(nodes, samples)
    data = json.loads((HERE/"anchor.json").read_text("ascii"))
    count = check_anchor(anchor.setup(), data, nodes, samples)
    print("PASS", count, "unfolded anchor rows and differentiated primitives")
    count = 0
    for i in range(len(wide.SCALES)):
        data = json.loads((wide.BASE/f"probe{i}.json").read_text("ascii"))
        count += check_anchor(wide.model(i), data, nodes, samples[::4])
    print("PASS", count, "unfolded rows at the eight additional breakpoints")


if __name__ == "__main__":
    main()
