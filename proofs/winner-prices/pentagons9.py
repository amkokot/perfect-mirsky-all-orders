"""The (5,7) and (5,8) pentagon gaps at actual order nine."""
from collections import Counter
import json
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import balance as b
from balance import Q, cos, disk, mul, unit
from rings import Sector, cap, directed, wave
from verify import partitions


FIXED = Q("1.58")
PAIR = {7: Q(".15"), 8: Q(".118")}
LOW, HIGH = Q(".45"), Q(".55")
CUTS = [Q(i, 100) for i in (50, 60, 78, 105, 147, 210)]


def ledger(sector, e):
    assert e in (7, 8) and sector.order == 9
    modes = {(5, 2), (7, 3), (8, 3)}
    expected = {(8,): 1, (7,): 2, (5, 4): 1, (5, 3): 1, (5,): 3}
    if e == 8:
        modes.add((9, 4))
        expected[9,] = 1
    rates = sector.rates(modes)
    assert rates[1][0] > FIXED > PAIR[e] > 0
    assert rates[2][0] > rates[2][1] > PAIR[e]
    if e == 7:
        assert rates[5][2]+HIGH**2*rates[2][1] > Q(".001")
        assert rates[5][2]+CUTS[-1]**2*rates[3][1] > Q(".002")
    h, normal = (8, Q(7, 8)) if e == 7 else (7, Q(5, 7))
    for z in sector.Z:
        assert mul(unit(-normal), z)[0]-cos(Q(1, h)) > Q(".017")
    counts = Counter(tuple(j for j in part if j >= 3) for part in partitions(9, 9)
                     if any(h in part for h, _ in modes))
    assert counts == expected


def prices(X, sector, e):
    if e == 8:
        yield "direct-nine", [sector.cost(X, [list(range(9))], 0)]
    for h, psi, s, rate in ((7, Q(5, 7), 3, PAIR[e]), (8, Q(7, 8), 4, FIXED)):
        F = sector.cost(X, [list(range(h))], rate)
        for name, E in directed(X, h, psi, 1, s, [0], [h], frequency=3):
            yield f"ring-{h}-{name}", [F, E]

    def defects(arrivals):
        psi, shift = (sector.R, 4) if e == 7 else (sector.L, 3)
        return directed(X, 5, psi, 1, shift, [0], arrivals, frequency=2)

    A = list(range(5))
    F = sector.cost(X, [A, list(range(5, 9))], 0)
    for name, E in defects([5]):
        yield "square-"+name, [F, E]

    w = wave(X, 5, 2)
    F = sector.cost(X, [A, [5, 6, 7]], FIXED)
    p = wave(X[5:], 3, 1)
    small = [cap(w, p, CUTS[0])] if e == 7 else []
    for name, E in defects([5, 8]):
        yield "triple-"+name, [F, E, *small]
    if e == 7:
        for l, r in zip(CUTS, CUTS[1:]):
            yield f"band-{int(100*l)}", [F, disk(w, p, l, r, 0, Q(1, 15))]

    # Two fixed points pay at least the cost of a transposition.
    F = sector.cost(X, [A, [5, 6], [7, 8]], 0)
    p, q = wave(X[5:], 2, 1), wave(X[7:], 2, 1)
    small = [cap(w, p, LOW), cap(w, q, LOW)] if e == 7 else []
    for name, E in defects([5]):
        yield "pairs-"+name, [F, E, *small]
    if e == 7:
        for sign in (-1, 1):
            yield f"large-{sign}", [F, disk(w, p, LOW, HIGH, Q(sign, 20), Q(1, 20))]


def cases(e):
    if e == 7:
        sector = Sector(Q(2, 5), Q(3, 7), Q(".75"), order=9)
    else:
        assert e == 8
        sector = Sector(Q(3, 8), Q(2, 5), Q(".24"), order=9)
    ledger(sector, e)
    X = b.marks(9)
    for name, forms in prices(X, sector, e):
        yield name, X, sector.Z, forms


if __name__ == "__main__":
    for e, rows in ((7, 62), (8, 56)):
        table = json.loads((HERE / f"pentagons9-{e}.json").read_bytes())
        total = 0
        for name, X, Z, forms in cases(e):
            total += b.check(X, Z, forms, table.pop(name))
        assert not table and total == 84*rows
        print(f"PASS (5,{e}) at 9: {e+1} winning partitions, {rows} rows, {total} strict checks")
