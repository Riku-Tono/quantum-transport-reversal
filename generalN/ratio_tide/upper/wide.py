"""Eight symmetric derivative probes around v, approximating Chebyshev nodes."""
import argparse
import json
from anchor import HERE, R, Q, setup, evaluate, require

BASE = HERE / "wide"
SCALES = (-9848, -8660, -6428, -3420, 3420, 6428, 8660, 9848)
OUTER = (255, R(Q(242, 1000)))
INNER = (156, R(Q(327, 1000)))
RADIUS = Q(15, 1000)


def position(i):
    return Q(66619729175, 10**11) + RADIUS*Q(SCALES[i], 10**4)


def model(i):
    data = json.loads((BASE / f"probe{i}.json").read_text("ascii"))
    for table in data:
        for row in table:
            degrees = [k if k < 15 else (k-15)%7 + 2 for k in range(len(row))]
            cap = sum(abs(c)*Q(3, 2)**d for d, c in zip(degrees, row))
            require(cap < 200*10**18, "complex magnitude")
    return setup(position(i), data)


def run(i, save):
    print("probe", i, position(i), flush=True)
    result = evaluate(model(i), OUTER, INNER)
    print(result, end="", flush=True)
    if save:
        (BASE / f"probe{i}.txt").write_text(result, encoding="ascii", newline="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("indices", type=int, nargs="*")
    parser.add_argument("--save", action="store_true")
    parser.add_argument("--propose", action="store_true", help="optional floating-point trial search only")
    args = parser.parse_args()
    for i in args.indices or range(len(SCALES)):
        if i not in range(len(SCALES)):
            parser.error("indices 0 to 7 only")
        if args.propose:
            from propose import propose
            trial = propose(.22963485289499074, float(R(position(i))))
            if args.save:
                BASE.mkdir(exist_ok=True)
                with (BASE / f"probe{i}.json").open("x", encoding="ascii", newline="\n") as f:
                    print(json.dumps(trial), file=f)
            else:
                print(json.dumps(trial))
        else:
            run(i, args.save)
