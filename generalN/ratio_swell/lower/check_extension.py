"""Merge primary and supplemental partitions, then recheck the complete tree."""
import csv
import gzip

import extend
from check import need, verify_tree


def check():
    v = extend.v
    v.prepare()
    parents = children = kept = empty = 0
    minimum = new_minimum = 10**9
    with gzip.open(extend.FILE, "rt", encoding="ascii", newline="") as f:
        records = iter(csv.reader(f))
        row = next(records, None)

        def expand(lo, hi, w):
            nonlocal row, children, new_minimum
            if not extend.restrict(lo, hi, w):
                return
            key = lo + hi + [w]
            if row and list(map(int, row[:9])) == key:
                need(len(row) == 83 and row[9] != "empty", "supplement columns")
                new_minimum = min(new_minimum, int(row[9]))
                children += 1
                keys.append(key)
                row = next(records, None)
                return
            for child in extend.split(lo, hi, w):
                expand(*child)

        for i in range(len(v.edges) - 1):
            keys = []
            path = v.BASE / ("parts/witness_%02d.csv.gz" % i)
            with gzip.open(path, "rt", encoding="ascii", newline="") as fp:
                for entry in csv.reader(fp):
                    key = list(map(int, entry[:9]))
                    if entry[9] == "empty":
                        empty += 1
                        keys.append(key)
                    elif int(entry[9]) >= extend.FLOOR:
                        minimum = min(minimum, int(entry[9]))
                        kept += 1
                        keys.append(key)
                    else:
                        parents += 1
                        for child in extend.split(key[:4], key[4:8], key[8]):
                            expand(*child)
            verify_tree(i, keys)
        need(row is None, "unread supplement")
    need(extend.FLOOR == 150000 < min(minimum, new_minimum), "strict margin")
    need(parents > 0 and children > 0 and kept > 0, "partitions")
    print("PASS parent count", parents, "retained", kept, "floor/1e8", minimum)
    print("PASS children", children, "floor/1e8", new_minimum)
    print("PASS merged tree", kept + empty + children, "empty", empty,
          "floor/1e8", min(minimum, new_minimum))


if __name__ == "__main__":
    check()
