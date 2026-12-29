"""Additional subdivisions of leaves with the smallest conditional bounds."""
import csv
import gzip
import time
from fractions import Fraction as Q

import verify as v


FLOOR = 150000
FILE = v.BASE / "supplement.csv.gz"


def split(lo, hi, w):
    candidate = w or v.default_pivot[hi[1]]
    a = max(lo[1], v.zmin[candidate - 544])
    b = min(1000, v.ceil(hi[1] * int(v.epochs[0][candidate - 544]), 10**6))
    sizes = [r - l for l, r in zip(lo, hi)]
    if not w:
        sizes[3] = b - a if candidate > 544 else 0
    widths = [weight * size if size > 1 else -1
              for weight, size in zip((32, 10, 5, 5), sizes)]
    v.need(max(widths) > 0, ("no further split", lo, hi, w))
    j = widths.index(max(widths))
    if j == 3 and not w:
        lo[3], hi[3], w = a, b, candidate
    mid = (lo[j] + hi[j]) // 2
    if j == 1 and sizes[j] >= 8:
        rounded = ((mid + 2) // 5) * 5
        if lo[j] < rounded < hi[j]:
            mid = rounded
    left, right = hi.copy(), lo.copy()
    left[j] = right[j] = mid
    yield lo.copy(), left, w
    yield right, hi.copy(), w


def restrict(lo, hi, w):
    lo[2] = max(lo[0], lo[2])
    lo[1] = max(lo[2], lo[1])
    if w:
        lo[3] = max(lo[3], lo[1])
        hi[3] = min(hi[3], v.ceil(hi[1] * int(v.epochs[0][w - 544]), 10**6))
        hi[1] = min(hi[1], hi[3])
    else:
        lo[3], hi[3] = lo[1], hi[1]
    hi[2] = min(hi[2], hi[1])
    hi[0] = min(hi[0], hi[2])
    return all(l <= h for l, h in zip(lo, hi))


def prove(generate=False):
    start = time.monotonic()
    # Change in the conditional estimate is strictly less than the
    # change in the hypothesis, since rho/A0-1 + Psi/c < 1.
    v.need(1 / v.a - 1 + Q(4, 52) < 1, "variance reserve")
    v.need(Q(FLOOR, 10**8) == 2 * Q(1, 800) - Q(1, 1000), "target")
    parents = accepted = empty = tried = 0
    minimum = 10**9
    with gzip.open(FILE, "wt" if generate else "rt", encoding="ascii", newline="") as fp:
        if generate:
            writer = csv.writer(fp, lineterminator="\n")
        else:
            source = iter(csv.reader(fp))
            pending = next(source, None)

        def visit(lo, hi, w):
            nonlocal accepted, empty, minimum, tried, pending
            if not restrict(lo, hi, w):
                return
            key = lo + hi + [w]
            if generate or (pending and list(map(int, pending[:9])) == key):
                weights = None if generate or pending[9] == "empty" else v.arr(list(map(int, pending[10:])))
                score, weights = v.check(lo, hi, weights, w or 544)
                tried += 1
                if score is None or score * 10**8 >= FLOOR:
                    if score is None:
                        record = key + ["empty"]
                        empty += 1
                    else:
                        floor = int(score * 10**8)
                        minimum = min(minimum, floor)
                        record = key + [floor] + list(weights)
                    if generate:
                        writer.writerow(record)
                    else:
                        v.need(list(map(str, record)) == pending, "supplement record")
                        pending = next(source, None)
                    accepted += 1
                    return
                v.need(generate, ("insufficient bound", key, float(score)))
            for child in split(lo, hi, w):
                visit(*child)

        for i in range(len(v.edges) - 1):
            name = v.BASE / ("parts/witness_%02d.csv.gz" % i)
            with gzip.open(name, "rt", encoding="ascii", newline="") as base:
                for row in csv.reader(base):
                    if row[9] == "empty" or int(row[9]) >= FLOOR:
                        continue
                    fields = list(map(int, row[:9]))
                    for child in split(fields[:4], fields[4:8], fields[8]):
                        visit(*child)
                    parents += 1
            if generate:
                print(i, parents, accepted, tried, round(time.monotonic() - start, 1), flush=True)
        if not generate:
            v.need(pending is None, "trailing rows")
    v.need(accepted > 0 and minimum >= FLOOR, "coverage")
    print("PASS supplement parents", parents, "children", accepted, "empty", empty,
          "floor/1e8", minimum, "tried", tried, "seconds", round(time.monotonic() - start, 2))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    args = parser.parse_args()
    v.prepare()
    prove(args.generate)
