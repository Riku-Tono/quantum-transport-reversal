"""Direct (exact-lattice, float64) evaluation of c_N(infinity, beta) at given sizes, single process.

    python exact_points.py 0.27 66296 66297 66298

Appends one line per size to results/exact_points.txt.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cinf  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))

if __name__ == "__main__":
    beta = float(sys.argv[1])
    with open(os.path.join(HERE, "results", "exact_points.txt"), "a", encoding="utf-8") as fh:
        for a in sys.argv[2:]:
            N = int(a)
            t = time.time()
            info = []
            Cp, Cm, Ce = (float(x) for x in cinf.c_fast(N, beta, parts=True, info=info))
            c = Cp + Cm + Ce
            line = (f"beta={beta} N={N} c={c:+.10e} C_int+={Cp:.12e} C_int-={Cm:.12e} C_exit={Ce:.12e} "
                    f"c/n^(1+beta)={c / (N - 1) ** (1 + beta):+.3e} margin={abs(c) / (abs(Cp) + abs(Cm) + abs(Ce)):.1e} "
                    f"CG={[(i, float(f'{r:.1e}')) for i, r in info]} [{time.time() - t:.0f}s]")
            print(line, flush=True)
            fh.write(line + "\n")
            fh.flush()
