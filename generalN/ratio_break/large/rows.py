"""Check the weighted-square row bounds for all n >= 65536. Python 3.10+, NumPy."""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "ratio_threshold/finite"))
from row import D, root, require

# All parameters D*x**b used here are certified by exact integer comparisons.
M0 = 16384
N0 = 65536
K = 8192


def up(a, b):
    return -((-a) // b)


def arr(values):
    return np.array(values, dtype=np.int64)


@lru_cache(maxsize=2)
def powers(b):
    return arr([root(Q(i,K), b) for i in range(K+1)])


def caps_grid(b, pivot, profiles):
    """For each pivot bound and each x-cell return an upper bound on D*T."""
    t = 1-b
    require(D == 10**9 and 0 < b < 1 and K % 64 == 0 and 1 <= pivot < K <= M0, "parameters")
    lo = powers(b)
    require(lo[1] > 0 and lo[-1] == D, "power grid")
    # F/D and G/D enclose (i/K)^t. Delta/D bounds the increment in y^t.
    F = arr([0] + [i*D**2 // (K*(int(lo[i])+1)) for i in range(1,K+1)])
    G = arr([0] + [up(i*D**2,K*int(lo[i])) for i in range(1,K+1)])
    G[-1] = D
    delta = G[1:]-F[:-1]
    require(min(delta) >= 0 and int(sum(map(int,delta))) < 2*D, "cell masses")
    require(0 <= min(G) and max(G) <= D, "distance factor")

    def bound(u):
        # z_{d+j}*(x+y)^t <= min(w^t, sqrt(u/1000)*max(w^t,w/(17/32)^b)).
        # Here w=min(1, (i+j+1)/K).
        q = isqrt(u*10**15)+1
        H = up(q*G,D)
        start = 17*K//32
        H[start:] = up(up(q*np.arange(start,K+1,dtype=np.int64),K)*D,lo[start])
        return np.minimum(G,H)

    # Indices K+1 and K+2 correspond to the cap w=1.
    tables = arr([np.r_[bound(u),D,D] for u in profiles])
    require(tables.min() >= 0 and tables.max() <= D, "distance cap")
    Y = np.arange(2,K+2,dtype=np.int64)
    V = lo[Y.clip(max=pivot)]+1
    caps = []
    for i in range(1,K+1):
        x = i-1
        count = K-x
        y = Y[:count]
        # Evaluate the monotone multiplier at ((i-1)/K,(j+1)/K).
        a = up(2*D*(x+2*y),3*(x+y))
        k = up(3*D*(x+y),2*(2*x+y))
        ratio = up(D*V[:count],max(1,int(lo[min(x,pivot)])))
        r = np.where(y<x,np.maximum(a,ratio),np.minimum(k,ratio))
        require(r.min()>0 and r.max()<=D*3//2, "square multiplier")
        if x == 0:
            require((r==D*3//2).all(), "left endpoint")
        terms = up(tables[:,i+2:i+2+count]*r,D)
        totals = terms @ delta[:count]
        caps.append([up(3*int(lo[i]+1)*int(v)*t.denominator,2*D**2*t.numerator)
                     for v in totals])
    return lo.tolist(), arr(caps).T.tolist()


def prove(b, pivot, profiles, constants):
    require(len(constants)==len(profiles), "profiles")
    lo, bounds = caps_grid(b, pivot, profiles)
    for u, T, ci in zip(profiles,bounds,constants):
        require(Q(M0,N0)/(1-b) < Q(ci,1000), "short row")
        c = ci*D//1000
        require(T[0] < c, "first cell")
        U = [up((v-c)*D**2,(lo[j] if v>c else lo[j+1]+1)**2)
             for j,v in enumerate(T)]
        U[:K//64] = [max(0,v) for v in U[:K//64]]
        J = 3*K//4
        require(max(U[J:])<0, ("last quarter",b,u,ci))
        tail = best = sum(U[J:])
        for val in reversed(U[:J]):
            tail += val
            best = max(best,tail)
        variation = sum(max(0,v-w) for w,v in zip(U,U[1:]))
        upper = Q(best,K*D)+Q(variation-U[-1],M0*D)
        require(upper<0, ("suffix",b,u,ci,upper))
        print(f"{b} {K} {pivot} {u} {ci} {up(upper.numerator*10**6,upper.denominator)}")


# Entries are (1000 times the pivot cap, 1000 times the row bound).
SCHEDULE = [
    (755, 559),
    (770, 564),
    (785, 568),
    (800, 572),
    (805, 574),
    (810, 575),
    (815, 576),
    (820, 577),
    (825, 578),
    (830, 579),
    (835, 580),
    (840, 581),
    (845, 582),
    (850, 583),
    (860, 584),
    (865, 585),
    (870, 586),
    (880, 587),
    (885, 588),
    (895, 589),
    (900, 590),
    (910, 591),
    (920, 592),
    (940, 594),
    (960, 596),
    (1000, 599),
]


if __name__ == "__main__":
    print("b K pivot 1000*u 1000*c ceil(10^6*upper)")
    caps, constants = zip(*SCHEDULE)
    prove(Q(9,40), 1000, caps, constants)
    print(f"PASS rows for n >= {N0} with Y = 17/32")
