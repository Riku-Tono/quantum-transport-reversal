"""Uniform bounds for the third term in taper.md (2). See leak.md.

Only scalar interval arithmetic is needed. No eigenvector samples.
"""
import sys
from pathlib import Path

for parent in Path(__file__).resolve().parents:
    packages = parent / '.codex_math_dependencies'
    if packages.is_dir():
        sys.path.insert(0, str(packages))
        break
from flint import arb as A, ctx

ctx.prec = 112
one = A(1)
m, L, rho = A(5000), A(4999), A('1.642')
t = m.log()
N = 1000
gap = A(5)


def check(test, *data):
    if not test:
        raise ArithmeticError(data)


def upper_steps():
    # Combine the first and second terms from report.md with section 5.
    # Average the square across the m rows BEFORE summing over q.
    rms = (4+(L+2)/(3*L)).sqrt()
    first = A('.305')*m.sqrt()*rms/L
    for factor, column, third, bound in [('1', '.269', '.078', '.278'),
                                         ('1', '.085', '.075', '.145'),
                                         ('.5', '.092', '.075', '.146')]:
        second = A(column)*(m/(2*L)).sqrt()
        check(first < A('.009'))
        check(A(factor)*first + second + A(third) < A(bound))
    a = one/2 + (1 + A(4)/27)/L
    b = m/L*(6 - 8*A(2).log() - 1/L)
    check(a < A('.501') and a.sqrt() < A('.708') and (a-b)/2 < A('.024'))
    check((m/6 + one/16)/L < A('.409')**2)
    check(((A('.85')**2 + A('.72'))*m/L).sqrt()
          + m.sqrt()*(A('1.645').sqrt()/L + 1/(3*L).sqrt()) < A('1.8'))
    check(one/2 + (t+1)/(m*rho) < A('.71')**2)
    check(m.log() > A('8.517') and A(4).log() < A('1.387'))
    check(1/(2*rho) < A('.305') and A('1.34')*(2*t+A('1.277'))/m < A('.016'))
    check(A('.72')*(1+A('.016')/m)/(1-A('.016')) < A('.75'))
    check(A('1.147')*3/A(4).log() < A('2.49'))
    check(A('2.49')*(one/2+A('1.016')**2*A('1.125')) < A('4.14'))
    check(A('4.14') < A('.18') + A('.24')*2*t)
    check(A('1.147')*(1+A('1.016')**2*A('1.5')) < A('2.93'))
    check(A('2.93') < A('.18') + A('.24')*(2*t-1) and A('2.93')/(2*t) < A('.18'))
    check(5/(gap.exp()-1)+A('.277') < A('.32'))
    check((1-1/m)*(1-1/(gap+A('1.387')))*gap/(gap+A('1.387')) > A('.45'))
    check((A('5.08')+A('.87')*(1/(2*one.exp()) + 4*t/m))/rho < A('3.2'))
    check(1/A('1.147') > A('.87'))
    check(sum(one/i for i in range(1, 21)) < A('3.60'))
    check(2*A(20).log()+2*(1+2/m).log()+A('1.16') < A('7.16'))
    check(19/(20*t/(2*t+A('7.16'))-t/(t-A('3.2'))) < A('3.5'))


def z(j):
    return 4*(A.pi()*min(j, N)/(2*N)).sin()**2


def phi(x):
    return x.log()/(x-1)  # no endpoint equals 1 since N is not divisible by 3


def inverse_moment(d):
    return 1/d**4 + A('.72')*sum((k+1)/(gap**(4-k)*d**(2+k)) for k in range(4))


def distant():
    # x < 2/N.  Then lambda >= 9 and r_* <= 1, Q_* <= lambda + .32.
    check(z(3) < A(-9).exp())
    check(inverse_moment(A('1.2')*9-A('.85')) < 1/gap**4)
    w = [4*A(-9).exp()/N, 4*A(-9).exp()/N*(A('9.32')/rho)**2]
    plus = [a*7*A('1.1')*9/gap**4 for a in w]
    minus = [a*A('4.5').exp()*A('3.3')/gap**4 for a in w]
    for j in range(2, N+1):
        zl, zh = z(j-1), z(j+2)
        d = 2*t - A('.85') + zl.log()
        check(d > 4)
        dp, dm = (A('3.5'), one/5) if zl >= A('.01') else (A(7), 1/zl.sqrt())
        w = zh*(2-zl/2)/N
        for s, c in enumerate((A('1.147')/phi(zh) + A('.0024'), (phi(zl)+A('.277'))/rho)):
            plus[s] += w*c*c*dp*t*inverse_moment(d)
            minus[s] += w*c*c*dm*A('3.3')/gap**4
    return plus, minus


def main():
    upper_steps()
    plus, minus = distant()
    # The signed off-diagonal entries of b and d cancel in v.
    plus.append(plus[1]+plus[0]/4)
    minus.append(minus[1]+minus[0]/4)
    check(A('.37')*t/A('1.645') > A('1.6'))
    scalar = [A('.61')*t, A('.87')*A('.61')*t-A('1.6'), A('.37')*A('.61')*t-A('1.6')]
    residual = [A('.18'), A('.13')*A('.61')*t+A('1.6'), A('.13')*A('.61')*t+A('1.69')]
    slope = [A('.545'), A('.305'), A('.5775')]
    g = [one, (t+1)/rho.sqrt()]
    g.append(g[1]+one/2)
    for s, name in enumerate('bdv'):
        diag = m.sqrt()/L*(A('.409')*scalar[s] + A('.708')*residual[s] + A('1.8')*slope[s])
        near = m.sqrt()/L*A('.71')*4*(gap.cosh()-1)/gap**2*g[s]/L.sqrt()
        far = m/L*(A('.501')*plus[s]+A('.024')*minus[s]).sqrt()
        print(name, 'far squared norms/m: even', plus[s], 'odd', minus[s])
        print(name, 'diagonal', diag, 'near', near, 'far', far)
        print(name, 'total', diag+near+far)
        check(diag+near+far < A(('.078', '.075', '.075')[s]))
    print('PASS')


if __name__ == '__main__':
    main()
