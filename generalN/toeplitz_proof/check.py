"""NumPy checks for the beta=1 Toeplitz commutators and even flows.

Run with python -X utf8 -B check.py [n ...]. Here n = N - 1.
All tests use float64 and are numerical checks, not a proof.
"""

import argparse
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np


DEFAULT_SIZES = (13, 32, 64, 128, 256, 512)
TOL = 1e-9


def square_norm(a):
    return np.sum(a * a)


def commutator(c, a):
    return c @ a - a @ c


def check_zero(a, name):
    error = np.max(np.abs(a))
    if not error <= TOL:
        raise AssertionError(f"{name}: max absolute error {error:.3e}")
    return error


def cut_flux(g, p, u):
    """Eigenvalues are descending. A cut after row k includes columns > k."""
    # Each upper-triangle entry enters at its row and leaves at its column.
    edges = np.triu(g, k=1) * p[:, None] * p[None, :]
    flux = np.cumsum(edges.sum(axis=1) - edges.sum(axis=0))
    error = check_zero(flux - np.cumsum(p * (u - p)), "cut identity")
    if flux.max() > 1 + TOL:
        raise AssertionError(f"cut bound: max flux {flux.max():.12g}")
    return flux.max(), error


def even_flow(c, dx, x, source, odd):
    """Repair the diagonal of the centered anticommutator with a unit shift."""
    n = len(x)
    xc = x - (n + 1) / 2
    b0 = (xc[:, None] + xc[None, :]) * odd / (n - 1)
    target = source - (2 / n) * np.eye(n)
    z = np.diag(target + commutator(c, b0)) / 2
    upper = np.diag(np.cumsum(z)[:-1], k=1)
    flow = b0 + (upper - upper.T)
    n0 = target + commutator(c, flow)
    n1 = dx * flow
    error = check_zero(np.diag(n0), "repaired diagonal")
    return n * square_norm(n0), square_norm(n1) / n, error


def check(n):
    if n < 2:
        raise ValueError("n must be at least 2")
    x = np.arange(1, n + 1, dtype=float)
    dx = x[:, None] - x[None, :]
    c = np.divide(1, np.abs(dx), out=np.zeros_like(dx), where=dx != 0)
    t = 1 / x
    r = t @ t
    e1 = np.zeros_like(c)
    e1[0, 0] = 1
    en = e1[::-1, ::-1]
    tt = np.outer(t, t)
    tt_rev = tt[::-1, ::-1]

    lam, v = np.linalg.eigh(c)
    if np.any(np.diff(lam) <= 0):
        raise AssertionError("eigenvalues are not numerically distinct")
    v = v[:, ::-1].copy()
    v *= np.sign(v[0])
    p = v[0]
    if not np.all(p > 0):
        raise AssertionError("zero first component")
    q = (v.T @ t) / p
    if not np.all(q > 0):
        raise AssertionError("nonpositive q")
    g = v.T @ (dx * c) @ v
    max_flux, flux_err = cut_flux(g, p, v.sum(axis=0))

    # S is the lower unit shift. Build V^T(S-S^T)V without forming S.
    shift = v[1:].T @ v[:-1]
    a_hat = (shift - shift.T) / (q[:, None] + q[None, :])
    b_hat = q[:, None] * a_hat * q[None, :]
    a = v @ a_hat @ v.T
    b = v @ b_hat @ v.T
    a_err = check_zero(commutator(c, a) - (e1 - en), "[C,A]")
    b_err = check_zero(commutator(c, b) - (tt - tt_rev), "[C,B]")

    e0, e_1, e_err = even_flow(c, dx, x, e1 + en, a)
    f0, f1, f_err = even_flow(c, dx, x, (tt + tt_rev) / r, b / r)
    return (
        square_norm(np.abs(g) @ p) / n,
        square_norm(dx * a) / n,
        square_norm(dx * (b / r)) / n,
        square_norm(dx * (a / 2 + b / r)) / n,
        e0, e_1, f0, f1, max_flux,
        max(a_err, b_err, flux_err, e_err, f_err),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sizes", type=int, nargs="*", default=DEFAULT_SIZES)
    args = parser.parse_args()
    print("Odd columns: squared norms of |G|p, [X,A], [X,B/R], [X,A/2+B/R], divided by n.")
    print("Even columns: n||N0||^2 and ||N1||^2/n for e and f. Errors are max absolute values.")
    print("     n       |G|p          A        B/R      combo         e0         e1         f0         f1    maxFlux     maxErr")
    for n in args.sizes:
        *values, error = check(n)
        print(f"{n:6d}" + "".join(f" {v:10.6f}" for v in values) + f" {error:10.2e}", flush=True)


if __name__ == "__main__":
    main()
