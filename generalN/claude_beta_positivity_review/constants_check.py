"""Constants of proof.md §§3-7, re-derived from the individual estimates.

Each line is the expression obtained by redoing the estimate in the text (see the review, §3.1),
maximised over 0 <= b <= 0.23 (and h <= 2^-34 where the text uses it), next to the constant
that the proof uses.  The proof is valid wherever "re-derived" <= "used".
"""
from math import sqrt

H = 2.0 ** -34


def values(b):
    s, a, t = 2 * b, 1 - 2 * b, 1 - b
    A = 1 / a
    p2b, p2s = 2 ** b, 2 ** s
    out = {}
    out["||f||_2 = (1-2s)^-1/2                         (4)"] = (1 / sqrt(1 - 2 * s), 4)
    out["row L2 norm of k  sqrt(2^(2s)/(1-2s))         (5)"] = (sqrt(2 ** (2 * s) / (1 - 2 * s)), 5)
    out["row L2 norm of k_h                            (6)"] = (sqrt(2 ** (2 * s) / (1 - 2 * s) + H ** (1 - 2 * s)), 6)
    out["int|k-k_h| / h^a = (2+2^s) A                  (8)"] = ((2 + p2s) * A, 8)
    out["||(L-L_h)z_h|| / h^a = 4A * 4                (32)"] = (16 * A, 32)
    out["||r||_2 / h^a = 5 + 16A + 1                  (40)"] = (5 + 16 * A + 1, 40)
    out["|z_h| on x>=1/2 = max(2^s-1,A-1) + 6*4       (28)"] = (max(p2s - 1, A - 1) + 24, 28)
    out["|z_h - f_h/m| = (2+2^s)A h^(a-s) + A + 24    (34)"] = ((2 + p2s) * A * H ** (a - s) + A + 24, 34)
    out["||W||_row = 2^b/t^2                           (2)"] = (p2b / t ** 2, 2)
    out["sup ||W(x,.)||_2 = sqrt(2^s A)/t            (2.5)"] = (sqrt(p2s * A) / t, 2.5)
    out["||T||_2 = sqrt(A)/t                           (2)"] = (sqrt(A) / t, 2)
    out["|Q(g,j)| / (|g||j|) = 2 * 2^b/t^2             (4)"] = (2 * p2b / t ** 2, 4)
    out["||W-W_h||_row / h^t = (4+6/t)2^b/t+(2+2^b)/t^2 (25)"] = ((4 + 6 / t) * p2b / t + (2 + p2b) / t ** 2, 25)
    out["iint|E-E_h| / h^t = 3/t^2                     (6)"] = (3 / t ** 2, 6)
    out["|B-B_h| / h^t = 2/t                           (3)"] = (2 / t, 3)
    out["(8): (2*2^b+2(2^b-1)+1)/t^2 + 4              (12)"] = ((2 * p2b + 2 * (p2b - 1) + 1) / t ** 2 + 4, 12)
    q_diag = 2 * 2 * 34            # 2 |w| |z_h - f_h/m| ||P||_1
    q_const = 2 * 12 / A           # (8) integrated against f^2 - f_h^2
    out["(10): 4*40*12 + 2.5*12 + 136 + 24/A + 800  (3000)"] = (4 * 40 * 12 + 2.5 * 12 + q_diag + q_const + 2 * 25 * 16, 3000)
    out["|Q(z_h,d_h)| / h^a = 192 + 128 + 20         (340)"] = (4 * 4 * 12 + 2 * 64 + 2.5 * 4 * 2, 340)
    out["|E_h(d_h)| / h^a = 24 + 2/t^2 + 4/t          (34)"] = (24 + 2 / t ** 2 + 4 / t, 34)
    out["A|z(1)-z_h(1)| / h^a = A + (A+160) + 64 + 112 (340)"] = (A + (A + 160) + 2 * 32 + 2 * 56, 340)
    out["(11) h^a part: 1/t^2 + 2*40 + 2*340         (800)"] = (1 / t ** 2 + 80 + 680, 800)
    out["(12) h^(1-3b) part: 3/(t(1-3b)) + 18         (31)"] = (3 / (t * (1 - 3 * b)) + 18, 31)
    return out


def main():
    grid = [0.23 * i / 2000 for i in range(2001)]
    worst = {}
    for b in grid:
        for name, (val, used) in values(b).items():
            if name not in worst or val > worst[name][0]:
                worst[name] = (val, used, b)
    ok = True
    print("estimate (constant used in the proof)                     re-derived max    used   at b")
    for name, (val, used, b) in worst.items():
        ok = ok and val <= used
        print(f"{name:56s} {val:12.4f} {used:8g}   {b:.4f}" + ("" if val <= used else "   EXCEEDED"))
    total_a = 3 + 800 + 240 + 3000 + 400 + 1600
    total_b = 50 + 31
    print(f"(13): h^a coefficients 3+800+240+3000+400+1600 = {total_a} (used 6500);  h^(1-3b): 50+31 = {total_b} (used 100)")
    # §7
    low = 6500 * H ** (1 - 2 * 0.21) + 100 * H ** (1 - 3 * 0.21)
    gain = min((1 - 2 * b) ** 2 / ((1 - b) ** 2 * (2 - b)) * (4 * b) / (1 - 4 * b) for b in grid if b >= 0.21)
    err = max(6500 * H ** (2 * b) + 100 * H ** b for b in grid if b >= 0.21)
    print(f"§7, 0 <= b <= 0.21: error <= {low:.4f} (text: < 0.04), needed < 0.27")
    print(f"§7, 0.21 <= b <= 0.23: first-cell gain / h^(1-2s) >= {gain:.4f} (text: > 1.35);  error / h^(1-2s) <= {err:.4f} (text: < 1.18)")
    print("all re-derived constants are within the constants used" if ok and total_a <= 6500 and total_b <= 100 and gain > err else "PROBLEM")


if __name__ == "__main__":
    main()
