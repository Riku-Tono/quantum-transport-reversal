"""Exact check of the three-site flux-reversal threshold. Run: python verify_rc.py
Requires SymPy (tested on 1.14). No data files or network required.
Route A adapts Wu & Cao, JCP 139, 044102 (2013), Eqs. (35)-(36).
Route B builds the full steady state from the Lindblad operators.
The specialization, comparison of gradients and sign test are our calculations.
"""
from itertools import combinations
import sympy as S

r = S.Symbol('r', real=True)
rc = (9 + 2*S.sqrt(133))/11

def check(ok):
    if not ok:
        raise ArithmeticError("symbolic check failed")

def rates():
    # q is the ratio of pure *coherence* decay rates, not a local site rate.
    q, z, u = S.symbols('q z u', real=True)
    def G(i, j):
        # z = s*d/Gamma. Fixed kappa/2 shifts only higher orders of the odd part.
        return (q if 3 in (i,j) else 1) + S.I*z*(i-j)
    def odd(i, j):
        l = 6-i-j
        # Positive transition rates = minus the off-diagonal elements of K.
        # The prefactor 2*J_ij*J_jl*J_li is J^3 for this specific triangle.
        B = (1/(G(j,i)*G(l,i)) + 1/(G(l,j)*G(l,i)) + 1/(G(l,j)*G(i,j)))
        return S.factor(S.im(S.diff(B,z).subs(z,0)))
    h = [odd(i,j) for i,j in [(1,2),(2,3),(1,3)]]
    # In units J^2/Gamma retain the constant and the leading odd correction.
    # u = s*J*d/Gamma**2. Even corrections do not affect the limit.
    a,b,c = [v+u*w for v,w in zip([2,2/q,1/(2*q)],h)]
    F = (a*b+b*c+c*a)/(2*a+b)
    leading = S.factor(2*S.diff(F,u).subs(u,0))
    print("h_12, h_23, h_13 =",h)
    print("Strong-noise limit in q =", leading)
    check(S.cancel(leading+(11*q**2-20*q-3)/(2*q**3*(2*q+1))) == 0)
    return S.factor(leading.subs(q,(1+r)/2))

def matrix(a,k,g):
    # J=1, signed slope a, extraction k, local rates g,g,r*g.
    H = S.Matrix([[0,1,S.Rational(1,2)], [1,a,1], [S.Rational(1,2),1,2*a]])
    y = S.symbols("y:9", real=True)
    rho = S.diag(*y[:3])
    pairs = list(combinations(range(3),2))
    for m,(i,j) in enumerate(pairs):
        rho[i,j] = y[3+2*m]+S.I*y[4+2*m]
        rho[j,i] = rho[i,j].conjugate()
    def dissipator(L):
        return L*rho*L.H - (L.H*L*rho+rho*L.H*L)/2
    E = S.eye(3)
    residual = S.I*(H*rho-rho*H) - k*dissipator(E[:,0]*E[:,2].T)
    for i,rate in enumerate((g,g,g*r)):
        residual -= rate*dissipator(E[:,i]*E[:,i].T)
    check(S.expand(S.trace(residual))==0)
    eq = [S.trace(rho)-1,residual[0,0],residual[1,1]]
    for i,j in pairs:
        eq.extend(residual[i,j].expand().as_real_imag())
    C, rhs = S.linear_eq_to_matrix(eq,y)
    check(rhs == S.eye(9)[:,0])
    return C

def exact():
    a,k,g,t = S.symbols("a k g t", real=True)
    C = matrix(a,k,g)
    D = 16*C.det(method='domain-ge')
    W = 16*k*C.minor_submatrix(0,2).det(method='domain-ge')
    cross = S.expand(W*D.subs(a,-a) - W.subs(a,-a)*D)
    f = 8*a*k**2*((1+r)*g+k)
    P = S.Poly(S.cancel(-cross/f),g)
    check(S.expand(cross+f*P.as_expr())==0)
    check(P.degree()==6)
    check(S.expand(P.nth(0)-k**2*(256*a**4+16*a**2*k**2+600*a**2+39*k**2+54))==0)
    check(S.expand(P.nth(6)-2*(1+r)**2*(2+r)*(11*r**2-18*r-41))==0)
    check(S.simplify(P.nth(6).subs(r,rc))==0 and rc>S.Rational(5,2))
    print("P0 =", S.factor(P.nth(0)))
    print("P6 =", S.factor(P.nth(6)))
    for i in range(6):
        v = S.Poly(P.nth(i).subs(r,t+S.Rational(5,2)),a,k,t,domain=S.QQ)
        check(min(v.coeffs())>0 and v.eval({a:1,k:1,t:0})>0)
        print("p%d: %d nonzero monomials, min coeff %s, positive at t=0 for a,k>0"
              % (i,len(v.terms()),min(v.coeffs())))
    # Short sign certificate and divergence law. x=r+k/g includes extraction.
    x = S.Symbol('x',real=True)
    A = 2*(x+1)**2*(x+2)*(11*x**2-18*x-41)
    B = (x+1)*(a**2*(16*x**3+540*x**2-456*x-2404)
                +39*x**3+168*x**2+51*x-258)
    L = 2*(a**4*(128*x**2+1424*x-3280)+a**2*(300*x**2+480*x+84)
             +27*x**2+135*x+162)
    check(S.cancel(P.as_expr()-(g**6*A+g**4*B+g**2*L).subs(x,r+k/g))==0)
    check(S.expand(P.nth(5)-k*S.diff(P.nth(6),r))==0)
    check(S.simplify(S.diff(A,x).subs(x,rc))>0)
    for label,poly in [('B',B),('L',L)]:
        val = S.Poly(poly.subs(x,t+S.Rational(5,2)),a,t)
        check(min(val.coeffs())>0 and val.eval({t:0,a:0})>0)
        print(label,"after shift =",val.as_expr())
    print("Exact identity for x=r+k/g and simple leading root checked.")
    Dg = S.Poly(D,g)
    check(Dg.degree()==5 and S.expand(Dg.LC()-4*k*(1+r)**3*(r+2))==0)
    # Physical current = J*W/D. Scale the difference by Gamma^3/(d J^3).
    return S.factor(-8*k**2*(1+r)*P.nth(6)/Dg.LC()**2)

if __name__ == "__main__":
    A, B = rates(), exact()
    check(S.cancel(A-B)==0)
    check(S.cancel(B+(11*r**2-18*r-41)/((r+1)**3*(r+2)))==0)
    check(S.solve(11*r**2-18*r-41,r) == [(9-2*S.sqrt(133))/11,rc])
    print("Both routes:",B)
    print("r_c =",rc,"~",rc.evalf(17))
    print("All exact checks passed.")
