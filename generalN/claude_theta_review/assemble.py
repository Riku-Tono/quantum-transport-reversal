"""finish.md の合算を独立に書き直したもの（mpmath 50 桁。区間演算ではない）。

 1. theta_proof/finish.py と同じ入力（各補題の表の値）から最終の下界を再計算する。
 2. 幅 m を大きくしたとき下界が悪化しないことを見る（「m = 6652 で最大」の点検）。
 3. 各入力を 1% 悪化させたときの最終下界の変化（どの補題に余裕が無いか）。
 4. M(n) > 2.219 (n >= 10000) を有理数で確かめる。

使い方:  python -X utf8 -B assemble.py
"""
from fractions import Fraction
import mpmath as mp

mp.mp.dps = 50

BASE = dict(
    D=(mp.mpf('1.321'), mp.mpf('.532'), mp.mpf('.366')),          # ||D_s||_2  (joint.md)
    dc=(mp.mpf('1.611'), mp.mpf('.714'), mp.mpf('.635')),         # d(M_s)     (theta.md)
    err=(mp.mpf('.738'), mp.mpf('.327'), mp.mpf('.384')),         # |L(M_s-T_s)|_* (theta.md)
    lin=(mp.mpf('.642'), mp.mpf('.172'), mp.mpf('.314')),         # |F V_s F|_* (weighted_v.md)
    rect=(mp.mpf('.278'), mp.mpf('.145'), mp.mpf('.146')),        # 長方形 (delta_proof §6)
    ca=(mp.mpf('.158'), mp.mpf('.0882'), mp.mpf('.116')),         # 定数項の隣接補正 (correction.md)
    cb=(mp.mpf('.0078'), mp.mpf('.002'), mp.mpf('.0036')),        # 一次項の隣接補正
    cr=(mp.mpf('.0055'), mp.mpf('.0031'), mp.mpf('.004')),        # 長方形の隣接補正
    Q=mp.mpf('2.26'),                                             # ||Q_0||_2
    qD=(mp.mpf('-.444'), mp.mpf('.707')),                         # <Q_0,D_b>, <Q_0,D_d> の下界
    qY=mp.mpf('.988'),                                            # <Q_0,Y_b+Y_d> の下界
    Yn=(mp.mpf('1.171'), mp.mpf('.218')),                         # ||Y_b||, ||Y_d||
    dY=mp.mpf('-.071'),                                           # <D_d,Y_d> の上界
    eY=(mp.mpf('.145'), mp.mpf('.074')),                          # |F(V-T(Y))F|_*: b+d, d
    M=mp.mpf('2.219'),
)
C = (mp.mpf('5.5'), mp.mpf('2.75'), mp.mpf('2.167'))
B = (mp.mpf(1), mp.mpf('.5'), mp.mpf('.5'))
OM = (mp.mpf(1), mp.mpf(0), mp.mpf('.5'))
K = mp.mpf('.305')


def assemble(m, inp=BASE, detail=False):
    m = mp.mpf(m)
    L = m - 1
    t = mp.log(m)
    Z = mp.pi**2/6
    mu = (2*L + 1)/(6*L)
    u, y, w, ea = [], [], [], []
    for i in range(3):
        tau = mp.mpf('1.5') if i == 2 else mp.mpf(1)
        rem = m/L*(4*K*tau*Z + 8*K*tau*mp.sqrt(m*Z)/L)/mp.sqrt(m)
        u.append(m/L*2/mp.sqrt(3)*inp['dc'][i] + rem + inp['ca'][i])
        y.append(inp['lin'][i] + inp['cb'][i])
        w.append(mp.sqrt(2*(inp['rect'][i] + inp['cr'][i])**2 + (K*C[i])**2/m))
        ea.append(m/L*inp['err'][i] + 2*mp.sqrt(mu)*inp['D'][i]/L + rem + inp['ca'][i])
    h = t + mp.mpf('.58')
    z = mp.sqrt(2*(4*K)**2*(2*h*h + 2*h + 2)/m)
    qa = [inp['qD'][i] - z*inp['D'][i] - inp['Q']*ea[i] for i in range(2)]
    qb = inp['qY']/3 - z*m/(2*L)*(inp['Yn'][0] + inp['Yn'][1]) - inp['Q']*(inp['eY'][0] + inp['cb'][0] + inp['cb'][1])
    mu3 = m/(4*L)
    ab = mu3*(inp['D'][1]*inp['Yn'][1] + inp['dY']) + ea[1]*y[1] + 2*mp.sqrt(mu)*inp['D'][1]*(inp['eY'][1] + inp['cb'][1])
    r = mp.mpf('.475')
    assert m/(m*mp.mpf('6.75')/mp.mpf('3.2') - 1) < r
    scale = mp.mpf('1.0001')
    assert Z/(Z - 1/(2*m)) < scale
    g = (2*mp.sqrt(2)*K*(mp.log(2*m) + mp.mpf('.58')) + mp.mpf('5.46'))*mp.sqrt(m)/(2*m - 1)
    X, Y, E, J = {}, {}, {}, {}
    for name, i, even in (('f', 1, True), ('v', 2, False), ('e', 0, True), ('d', 1, False)):
        l = K*OM[i]*mp.mpf('1.14')/mp.sqrt(m)
        j = mp.mpf('.81')*2/(2*m - 1) if even else K*(B[i] + OM[i])/m
        sq = 2*(u[i]**2 + 2*w[i]**2 + 2*u[i]*K*C[i]/mp.sqrt(m))
        if even:
            assert qa[i] < 0
            Wn = inp['Q']*scale*mp.sqrt(r*(1 + 1/(2*m - 1)))
            sq += Wn**2 - 4*r*scale*qa[i] + 4*w[i]*Wn
        X[name] = mp.sqrt(sq) + l + (g if even else 0)
        J[name] = 2*mp.sqrt(2)*K*B[i]/mp.sqrt(m*L) + j
        Y[name] = mp.sqrt(2)*y[i] + J[name]
        E[name] = l + mp.sqrt(2)*K*C[i]/mp.sqrt(m) + (g if even else 0)
    Zs = {s: mp.sqrt(X[s]**2 + mp.mpf('3.2')**2*Y[s]**2) for s in 'fved'}
    Lst = lambda a, b: E[a]*Y[b] + X[a]*J[b] + E[b]*Y[a] + X[b]*J[a]
    raw = (Zs['f']*Zs['v'] + Zs['e']*Zs['d']/2)/mp.mpf('3.199')
    ce = 4*ab + r*scale*max(mp.mpf(0), -qb) + Lst('f', 'v') + Lst('e', 'd')/2
    low = inp['M'] - (raw + ce)/2
    if detail:
        print("   u =", [mp.nstr(v, 6) for v in u], " y =", [mp.nstr(v, 6) for v in y], " w =", [mp.nstr(v, 6) for v in w])
        print("   e_A =", [mp.nstr(v, 6) for v in ea], " z_* =", mp.nstr(z, 6))
        print("   q_A =", [mp.nstr(v, 6) for v in qa], " q_B =", mp.nstr(qb, 6), " a_B =", mp.nstr(ab, 6))
        print("   Z_f,Z_v,Z_e,Z_d =", [mp.nstr(Zs[s], 6) for s in 'fved'])
    return low, raw, ce


def main():
    low, raw, ce = assemble(6652, detail=True)
    print(f"1. m=6652: ノルム積の和 {mp.nstr(raw, 12)} (<3.054)   混合項の損失 {mp.nstr(ce, 12)} (<.718)   下界 {mp.nstr(low, 12)} (>.333)")
    print("2. 幅を大きくしたときの下界（同じ一様定数）")
    for m in (6652, 7000, 10**4, 10**5, 10**6, 10**9, 10**15):
        low_, raw_, ce_ = assemble(m)
        print(f"   m={m:>16d}: ノルム積 {mp.nstr(raw_, 8)}  混合 {mp.nstr(ce_, 8)}  下界 {mp.nstr(low_, 8)}")
    print("3. 各入力を 1% 悪化させたときの下界の低下（m = 6652）")
    rows = []
    for key, val in BASE.items():
        if key == 'M':
            continue
        if isinstance(val, tuple):
            for i in range(len(val)):
                worse = list(val)
                sign = -1 if key in ('qD', 'dY') else 1      # 下界は下げ、上界は上げる
                if key == 'qY':
                    sign = -1
                worse[i] = val[i] + sign*abs(val[i])*mp.mpf('.01')
                inp = dict(BASE)
                inp[key] = tuple(worse)
                rows.append((float(low - assemble(6652, inp)[0]), f"{key}[{i}]"))
        else:
            sign = -1 if key == 'qY' else 1
            inp = dict(BASE)
            inp[key] = val + sign*abs(val)*mp.mpf('.01')
            rows.append((float(low - assemble(6652, inp)[0]), key))
    rows.sort(reverse=True)
    for dv, name in rows:
        print(f"   {name:<8s} {dv:+.5f}")
    tot = sum(dv for dv, _ in rows)
    print(f"   合計 {tot:+.5f}（全入力が同時に 1% 悪化したときの低下）。余裕 {float(low):.3f} はおよそ {float(low)/tot:.1f}% の一斉悪化で消える。")
    # 4. M(n)
    n0 = 10000
    Hsum = Fraction(0)
    acc = Fraction(0)
    for j in range(1, n0 + 1):
        acc += Hsum/(j*j)
        Hsum += Fraction(1, j)
    lowM = Fraction(5)/(Fraction(1645, 1000)**2)*acc
    print(f"4. 5/1.645^2 * sum_(j<=10000) H_(j-1)/j^2 = {float(lowM):.8f} > 2.219: {lowM > Fraction(2219, 1000)}")


if __name__ == '__main__':
    main()
