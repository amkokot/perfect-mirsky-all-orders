"""Physical price certificates for (4,7) and (5,6) at order ten."""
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
from rings import Sector, aligned_merges, cap, directed, projected, wave
from verify import partitions


TRIPLE, REST, FIXED = Q(".0666"), Q(".87"), Q(".94")
SMALL, SQUARE = Q(".40"), Q(".09")
CUTS = [Q(i, 100) for i in (68, 88, 114, 138, 170)]


def ledger(sector, d):
    assert sector.order == 10
    if d == 4:
        modes = {(4, 1), (7, 2), (8, 2), (9, 2), (10, 3)}
        rates = sector.rates(modes)
        assert min(rates[1]) > FIXED and min(rates[2]+rates[3][::2]) > REST
        assert FIXED > REST > TRIPLE > 0 and rates[3][1] > TRIPLE
        assert rates[4][1]+CUTS[-1]**2*rates[5][1] > Q(".004")
        for h, margin in ((9, Q(".017")), (10, Q(".00003"))):
            for z in sector.Z:
                assert mul(unit(Q(-5, h)), z)[0]-cos(Q(1, h)) > margin
        expected = {(10,): 1, (9,): 1, (8,): 2, (7,): 3, (4,): 7,
                    (5, 4): 1, (6, 4): 1, (4, 4): 2}
    else:
        assert d == 5
        modes = {(5, 1), (6, 1), (7, 1), (8, 1), (10, 2)}
        rates = sector.rates(modes)
        assert min(rates[1]+rates[2]+rates[3]) > SMALL > SQUARE > 0
        assert min(rates[4]) > SQUARE
        expected = {(10,): 1, (8,): 2, (7,): 3, (6,): 4, (6, 4): 1,
                    (5,): 5, (5, 4): 1, (5, 5): 1}
    counts = Counter(tuple(h for h in part if h >= 4) for part in partitions(10, 10)
                     if any(h in part for h, _ in modes))
    assert counts == expected


def double(X, sector, d):
    A, B = list(range(d)), list(range(d, 2*d))
    if d == 4:
        psi, rate, tail, shift = sector.R, REST, [8], 3
        lo, split = Q(".72"), Q(".08")
    else:
        assert d == 5
        psi, rate, tail, shift = sector.L, 0, [], 1
        lo, split = Q(".73"), Q(".065")
    merges = aligned_merges(X, sector, A, B, rate)
    F = sector.cost(X, [A, B], rate)
    w, p = wave(X, d, 1), wave(X[d:], d, 1)
    small = cap(w, p, lo)
    for name, E in projected(X, d, 1, psi, [d, *tail], period=d):
        yield "two-low-"+name, [F, E, small, *merges]
    order = cap(w, p, 1)
    same = disk(w, p, lo, 1, 0, split)
    if d == 4:
        yield "aligned", [F, same, order, *merges]
    else:
        for copy, Y in enumerate((X, X[5:]+X[:5])):
            for name, E in projected(Y, 10, 1, psi, [], period=5):
                yield f"fuse-{copy}-{name}", [F, E, same, order, *merges]
    for side in (-1, 1):
        arc = disk(w, p, lo, 1, side*(Q(1, d)+split)/2, (Q(1, d)-split)/2)
        Y = X.copy()
        for i in range(d):
            Y[2*i] = X[i]
            Y[(2*i+side) % (2*d)] = X[d+i]
        for name, E in directed(Y, 2*d, psi, 2, shift, [0, 1], tail, frequency=1):
            yield f"lace-{side}-{name}", [F, E, arc, order, *merges]


def fourth(X, sector):
    for h, k, shift in ((10, 3, 4), (9, 2, 6), (7, 2, 4)):
        psi = sector.L if h == 7 else Q(5, h)
        F = sector.cost(X, [list(range(h))], FIXED if h == 9 else REST)
        if h == 7:
            q = wave(X[7:], 3, 1)
            F = combine((1, F), (TRIPLE-REST, her(q, q)))
        for name, E in directed(X, h, psi, 1, shift, [0], [] if h == 10 else [h], frequency=k):
            yield f"ring-{h}-{name}", [F, E]

    A = list(range(4))
    F = sector.cost(X, [list(range(8))], REST)
    for name, E in projected(X, 8, 1, sector.R, [8], period=4):
        yield "eight-"+name, [F, E]
    # Put actual triples into distinct slots; the other marks pay REST.
    q, v = wave(X[4:], 3, 1), wave(X[7:], 3, 1)
    F = combine((1, sector.cost(X, [A], REST)), (TRIPLE-REST, her(q, q)),
                (TRIPLE-REST, her(v, v)))
    G = sector.cost(X, [A, list(range(4, 10))], 0)
    for name, E in projected(X, 4, 1, sector.R, [4], period=4):
        yield "slots-"+name, [F, E]
        yield "six-"+name, [G, E]

    F = sector.cost(X, [A, list(range(4, 9))], REST)
    w, p = wave(X, 4, 1), wave(X[4:], 5, 1)
    low = cap(w, p, CUTS[0])
    for name, E in projected(X, 4, 1, sector.R, [4, 9], period=4):
        yield "weak-low-"+name, [F, E, low]
    for l, r in zip(CUTS, CUTS[1:]):
        yield f"weak-mid-{int(100*l)}", [F, disk(w, p, l, r, 0, Q(1, 20))]


def fifth(X, sector):
    for h in (7, 8):
        yield f"direct-{h}", [sector.cost(X, [list(range(h))], SMALL)]
    for extra in (0, 4):
        cycles = [list(range(6))]
        if extra:
            cycles.append(list(range(6, 10)))
        F = sector.cost(X, cycles, SMALL)
        for name, E in directed(X, 6, sector.R, 1, 2, [0], [6], frequency=1):
            yield f"six-{extra}-{name}", [F, E]
    for h in (5, 10):
        F = sector.cost(X, [list(range(h))], SQUARE)
        for name, E in projected(X, h, 1, sector.L, [5] if h == 5 else []):
            yield f"ring-{h}-{name}", [F, E]


def cases(d):
    if d == 4:
        sector = Sector(Q(1, 4), Q(2, 7), Q(".57"), order=10)
    else:
        assert d == 5
        sector = Sector(Q(1, 6), Q(1, 5), Q(".91"), order=10)
    ledger(sector, d)
    X = b.marks(10)
    for name, forms in (fourth if d == 4 else fifth)(X, sector):
        yield name, X, sector.Z, forms
    for name, forms in double(X, sector, d):
        yield name, X, sector.Z, forms


if __name__ == "__main__":
    for d, rows in ((4, 140), (5, 84)):
        table = json.loads((HERE / f"ten{d}.json").read_bytes())
        total = 0
        for name, X, Z, forms in cases(d):
            total += b.check(X, Z, forms, table.pop(name))
        assert not table and total == rows*103
        print(f"PASS ({d},{11-d}) at 10: 18 winner partitions, {rows} rows, {total} strict checks")
