"""Projected tied shifts and the (5,8) sector at order twelve."""
from collections import Counter
import json
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import balance as b
from balance import Q, combine, cos, disk, her, mul, unit
from rings import Sector, cap, directed, double_five, projected, wave
from verify import partitions


PAID, FIXED = Q(".246"), Q("1.63")
ELEVEN = Q(9, 11)


def ledger(sector):
    rates = sector.rates({(5, 2), (8, 3), (10, 4), (11, 4)})
    for z in sector.Z:
        assert mul(unit(-ELEVEN), z)[0] - cos(Q(1, 11)) > Q(".005")
    counts = Counter()
    for part in partitions(12, 12):
        rest = list(part)
        if rest[0] in (11, 10, 8):
            active = (rest.pop(0),)
            if active == (8,) and 3 in rest:
                active += (rest.pop(0),)
        elif 5 in part:
            rest.remove(5)
            active = (5,)
            if rest[0] >= 5:
                active += (rest.pop(0),)
            while 3 in rest:
                rest.remove(3)
                active += (3,)
        else:
            continue
        if sum(active) == 11:
            assert rest == [1] and min(rates[1]) > FIXED
        else:
            assert all(min(rates[h]) > PAID for h in rest)
        counts[active] += 1
    assert counts == {(11,): 1, (10,): 2, (8,): 4, (8, 3): 1, (5,): 6,
                      (5, 7): 1, (5, 6): 1, (5, 3): 4, (5, 3, 3): 1, (5, 5): 2}


def triples(X, sector, twice):
    cycles = [list(range(5)), [5, 6, 7]]
    if twice:
        cycles.append([8, 9, 10])
    F = sector.cost(X, cycles, FIXED if twice else PAID)
    w, p = wave(X, 5, 2), wave(X[5:], 3, 1)
    lo, hi = Q(".54"), Q("1.10")
    small = [cap(w, p, lo)]
    if twice:
        q = wave(X[8:], 3, 1)
        small.append(cap(w, q, lo))
    # No ordering on the small branch. Either small triple may be named first.
    for name, E in projected(X, 5, 2, sector.L, [5, 11 if twice else 8]):
        yield "low-"+name, [F, E, *small]

    high = combine((-1, cap(w, p, hi)))
    if not twice:
        yield "high", [F, high]
        yield "mid", [F, disk(w, p, lo, hi, 0, Q(1, 15))]
        return

    order = cap(p, q, Q(1))
    yield "high", [F, high, order]
    split, cut = Q(".80"), Q(".28")
    for l, r in ((lo, split), (split, hi)):
        T = disk(w, p, l, r, 0, Q(1, 15))
        for side in (-1, 0, 1):
            K = disk(w, q, cut, r, Q(side, 6), Q(1, 6)) if side else cap(w, q, cut)
            yield f"mid-{int(100*l)}-{side}", [F, T, K, order]


def cases8():
    sector = Sector(Q(3, 8), Q(2, 5), Q(".68"))
    ledger(sector)
    X, Z = b.marks(12), sector.Z
    F = sector.cost(X, [list(range(11))], FIXED)
    for name, E in directed(X, 11, ELEVEN, 1, 4, [0], [11], frequency=4):
        yield "eleven-"+name, X, Z, [F, E]

    F = sector.cost(X, [list(range(10))], PAID)
    for name, E in projected(X, 10, 2, sector.L, [10]):
        yield "ten-"+name, X, Z, [F, E]

    F = sector.cost(X, [list(range(8))], PAID)
    for name, E in directed(X, 8, sector.R, 1, 4, [0], [8], frequency=3):
        yield "eight-"+name, X, Z, [F, E]

    F = sector.cost(X, [list(range(8)), [8, 9, 10]], FIXED)
    w, p = wave(X, 8, 3), wave(X[8:], 3, 1)
    cuts = [Q(k, 100) for k in (36, 50, 67, 92, 110)]
    small = cap(w, p, cuts[0])
    for name, E in directed(X, 8, sector.R, 1, 4, [0], [8, 11], frequency=3):
        yield "oct-low-"+name, X, Z, [F, E, small]
    for l, r in zip(cuts, cuts[1:]):
        yield f"oct-mid-{int(100*l)}", X, Z, [F, disk(w, p, l, r, 0, Q(1, 24))]
    yield "oct-high", X, Z, [F, combine((-1, cap(w, p, cuts[-1])))]

    for h in (0, 7, 6):
        cycles = [list(range(5))]
        if h:
            cycles.append(list(range(5, 5+h)))
        F = sector.cost(X, cycles, FIXED if h == 6 else PAID)
        for name, E in projected(X, 5, 2, sector.L, [5, 11] if h == 6 else [5]):
            yield f"five-{h}-{name}", X, Z, [F, E]

    for prefix, twice in (("tri-", False), ("twice-", True)):
        for name, forms in triples(X, sector, twice):
            yield prefix+name, X, Z, forms

    for name, forms in double_five(X, sector, PAID, 2, sector.L, Q(".78"), Q(".06")):
        yield name, X, Z, forms


if __name__ == "__main__":
    table = json.loads((HERE / "rings8.json").read_bytes())
    total = 0
    for name, X, Z, forms in cases8():
        total += b.check(X, Z, forms, table.pop(name))
    assert not table and total == 226*147
    print("PASS (5,8) at 12: 23 winner partitions, 226 rows,", total, "strict checks")
