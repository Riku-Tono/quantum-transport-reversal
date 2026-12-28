"""Sanity tests of certify_F.py (the certificate must fail when it should).
1. With the main term set to zero the test must be rejected.
2. With deliberately bad flows (zero proposal, only the exact diagonal repair) it must be rejected.
3. The certified lower bound must lie below the floating-point value of Delta F / a.
"""
from fractions import Fraction as Fr
import numpy as np
import certify_F as cf
from core import deltaF

n = 24
ex = cf.Exact(n)
a0, a1 = Fr(1, 100), Fr(2, 100)
lb = cf.certify_interval(ex, a0, a1)
true_min = min(deltaF(n, a)/a for a in np.linspace(0.01, 0.02, 11))
print("n=%d [%s,%s]: certified lower bound %.6f, float min of DeltaF/a %.6f" % (n, a0, a1, float(lb), true_min))
assert lb is not None and float(lb) < true_min

m1 = ex.m1
ex.m1 = Fr(0)
print("main term removed ->", cf.certify_interval(ex, a0, a1))
assert cf.certify_interval(ex, a0, a1) is None
ex.m1 = m1

orig = cf.float_flows
cf.float_flows = lambda n, astar, S: [np.zeros((n, n)) for _ in S]
print("zero flows (diagonal repair only) ->", cf.certify_interval(ex, a0, a1))
assert cf.certify_interval(ex, a0, a1) is None
cf.float_flows = orig
print("all self-tests passed")
