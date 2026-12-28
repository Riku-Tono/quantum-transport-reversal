"""Run all finite certificates, then check the numerical margins of the tail proof."""
from fractions import Fraction as F
import os
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / ".codex_math_dependencies"))
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def margins():
    """Rational checks for the estimates in ja/generalN/beta_positivity/proof.md."""
    b = F(23, 100)
    s, t, a = 2*b, 1-b, 1-2*b
    # 2^b < u and 2^s < u^2
    u = F(59, 50)
    check(u**100 > 2**23, "power bound")
    check(1/(1-2*s) < 4**2 and 2/(1-2*s) <= 5**2, "L2 kernels")
    check((2+u*u)/a <= 8, "row bound")
    check(F(21, 10)**46 < F(3, 2)**100 and s*F(21, 10)*F(3, 2) < 2, "left half derivative")
    check(u/t**2 < 2 and u**2/a/t**2 < F(5, 2)**2, "W row norms")
    check(1/a/t**2 < 4, "linear functionals")
    check(4+6/t <= 12 and 12*u/t+(2+u)/t**2 < 25, "weight error")
    check(3/t**2 < 6 and 2/t < 3, "exit error")
    check((2*u + 2*(u-1) + 1)/t**2 + 4 < 12, "w/m^2")
    check(4*40*12 + 30 + 136 + 24 + 2*25*4**2 <= 3000, "quadratic error")
    check(340+24+(2/t+4)/t < 400, "shift terms")
    check(2+(2+4*40)+2*(4+28)+2*56 <= 340, "endpoint")
    check(2/t+2*40+2*340 < 800 and 3/t/(1-3*b)+18 <= 31, "linear errors")
    check(3000+400+1600+800+240+3 <= 6500 and 50+31 <= 100, "total error")
    cut = F(21, 100)
    check(34*(1-2*cut) >= 19 and 34*(1-3*cut) >= 12, "low beta exponents")
    check(F(6500, 2**19)+F(100, 2**12) < F("0.04"), "low beta error")
    gain = a*a / ((1-cut)**2 * (2-cut)) * (4*cut)/(1-4*cut)
    check(gain > F("1.35"), "first cell gain")
    check(34*cut >= 7 and F(6500, 2**14)+F(100, 2**7) < F("1.18"), "tail error")
    check((F("1.35")-F("1.18"))/2 > F(1, 32), "uniform bound")
    check(F(25, 2**32)+F(6500, 2**216)+F(100, 2**124) < F("0.00000095"),
          "counterexample for the rounded input")
    print("PASS large-n inequalities and rounded-input counterexample")


def main():
    if len(sys.argv) != 1:
        raise SystemExit("Usage: python generalN/beta_positivity/verify.py")
    import flint
    import numpy as np
    print(f"Python {sys.version.split()[0]}, numpy {np.__version__}, python-flint {flint.__version__}")
    for script in ("small/check_small.py", "blocks/check_blocks.py",
                   "root/certify.py", "root/critical.py"):
        print(f"\n--- {script} ---", flush=True)
        with np.errstate():
            runpy.run_path(str(HERE / script), run_name="__main__")
    print("\n--- tail estimates ---")
    margins()
    print("PASS all checks")


if __name__ == "__main__":
    main()
