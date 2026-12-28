"""At and below beta*: is c_N(infinity, beta) positive for every N?  Direct evaluation on the exact lattice.

Every N from 3 to 3000, then N = 5000, 10^4, 2*10^4, 5*10^4, 10^5.
Run:  python positivity.py        (about 15 min, single process)
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cinf  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))

if __name__ == "__main__":
    t0 = time.time()
    with open(os.path.join(HERE, "results", "positivity.txt"), "w", encoding="utf-8") as fh:
        def log(s):
            print(s, flush=True)
            fh.write(s + "\n")
            fh.flush()

        for beta in (0.2298033, 0.2295, 0.2, 0.1):
            worst = (1e300, None)
            nneg = 0
            for N in list(range(3, 3001)) + [5000, 10000, 20000, 50000, 100000]:
                c = cinf.c_dense(N, beta) if N <= 400 else cinf.c_fast(N, beta)
                r = c / (N - 1) ** (1 + beta)
                if r < worst[0]:
                    worst = (r, N)
                if c <= 0:
                    nneg += 1
                if N in (3, 10, 100, 1000, 3000, 10000, 100000):
                    log(f"    beta={beta} N={N}: c={c:+.8e}  c/n^(1+beta)={r:+.6f}")
            log(f"beta={beta}: N = 3..3000 and 5000, 1e4, 2e4, 5e4, 1e5: non-positive values: {nneg}; "
                f"smallest c/n^(1+beta) = {worst[0]:+.6f} at N={worst[1]}  [{time.time() - t0:.0f}s]")
