"""Direct (5,9) at thirteen, without any radius-profile assumptions."""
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


BASE, PAID = Q(".273"), Q(".68")
CUTS = {
    (13, 13): (15, 24, 40, 60),
    (9, 4): (44, 50, 60, 75, 95, 120),
    (5, 4): (65, 86, 118),
    (5, 6): (65, 86, 118, 145, 170),
}


def ledger(sector):
    assert sector.order == 13 and (sector.L, sector.R) == (Q(1, 3), Q(1, 2))
    modes = {(5, 1), (9, 2), (10, 2), (11, 2), (13, 3)}
    rates = sector.rates(modes)
    for h, margin in ((11, Q(".014")), (13, Q(".0006"))):
        for z in sector.Z:
            assert mul(unit(Q(-5, h)), z)[0]-cos(Q(1, h)) > margin
    assert min(rates[1]+rates[2]+rates[3][::2]) > PAID > BASE
    assert rates[3][1] > BASE
    counts = Counter()
    for part in partitions(13, 13):
        if any(h in part for h, _ in modes):
            counts[tuple(h for h in part if h >= 4)] += 1
    assert counts == {(13,): 1, (11,): 2, (10,): 3, (9,): 4, (9, 4): 1,
                      (5,): 10, (5, 4): 4, (5, 4, 4): 1, (6, 5): 2,
                      (7, 5): 1, (8, 5): 1, (5, 5): 3}
    for (h, j), cuts in CUTS.items():
        assert 0 < cuts[0] and all(l < r for l, r in zip(cuts, cuts[1:]))
        k, v = {13: (3, 2), 9: (2, 1), 5: (1, 1)}[h]
        assert rates[h][k]+Q(cuts[-1], 100)**2*rates[j][v] > Q(".001")


def ratios(X, sector, h, j):
    cuts = [Q(k, 100) for k in CUTS[h, j]]
    if h == 13:
        F = sector.cost(X, [list(range(13))], 0)
        w, p = wave(X, h, 3), wave(X, h, 2)
        defects = directed(X, h, Q(5, 13), 1, 5, [0], [], frequency=3)
        width = Q(1, 13)
    else:
        F = sector.cost(X, [list(range(h)), list(range(h, h+j))], PAID if j == 6 else BASE)
        w, p = wave(X, h, 2 if h == 9 else 1), wave(X[h:], j, 1)
        if h == 9:
            defects = directed(X, 9, sector.L, 1, 5, [0], [9], frequency=2)
        else:
            defects = projected(X, 5, 1, sector.R, [5, 5+j])
        width = Q(1, h*j)
    small = cap(w, p, cuts[0])
    for name, E in defects:
        yield "low-"+name, [F, E, small]
    for l, r in zip(cuts, cuts[1:]):
        yield f"mid-{int(100*l)}", [F, disk(w, p, l, r, 0, width)]


def two_squares(X, sector):
    F = sector.cost(X, [list(range(5)), list(range(5, 9)), list(range(9, 13))], 0)
    w, p, q = wave(X, 5, 1), wave(X[5:], 4, 1), wave(X[9:], 4, 1)
    lo, split, hi = Q(".70"), Q(".85"), Q(CUTS[5, 4][-1], 100)
    assert 0 < Q(".45") < lo < split < hi
    small = [cap(w, y, lo) for y in (p, q)]
    for name, E in projected(X, 5, 1, sector.R, [5]):
        yield "low-"+name, [F, E, *small]
    order = cap(p, q, 1)
    for l, r in ((lo, split), (split, hi)):
        T = disk(w, p, l, r, 0, Q(1, 20))
        for side in (-1, 0, 1):
            K = disk(w, q, Q(".45"), r, Q(side, 8), Q(1, 8)) if side else cap(w, q, Q(".45"))
            yield f"mid-{int(100*l)}-{side}", [F, T, K, order]


def pentagons(X, sector):
    A, B = list(range(5)), list(range(5, 10))
    q = wave(X[10:], 3, 1)
    correction = combine((BASE-PAID, her(q, q)))
    ten = combine((1, sector.cost(X, [A+B], PAID)), (1, correction))
    for name, E in projected(X, 10, 1, sector.R, [10]):
        yield "ten-"+name, [ten, E]

    # Negate precisely the same relaxed cost just excluded on every ten-cycle.
    merges = [combine((1, M), (-1, correction)) for M in aligned_merges(X, sector, A, B, PAID)]
    F = combine((1, sector.cost(X, [A, B], PAID)), (1, correction))
    w, p = wave(X, 5, 1), wave(X[5:], 5, 1)
    lo, split = Q(".70"), Q(".07")
    small = cap(w, p, lo)
    for name, E in projected(X, 5, 1, sector.R, [5, 10]):
        yield "two-low-"+name, [F, E, small, *merges]
    order = cap(w, p, 1)
    same = disk(w, p, lo, 1, 0, split)
    for copy, Y in enumerate((X, X[5:10]+X[:5]+X[10:])):
        for name, E in projected(Y, 10, 1, sector.R, [10]):
            yield f"fuse-{copy}-{name}", [F, E, same, order, *merges]
    for side in (-1, 1):
        arc = disk(w, p, lo, 1, side*(Q(1, 5)+split)/2, (Q(1, 5)-split)/2)
        Y = X.copy()
        for i in range(5):
            Y[2*i] = X[i]
            Y[(2*i+side) % 10] = X[5+i]
        for name, E in directed(Y, 10, sector.R, 2, 3, [0, 1], [10], frequency=1):
            yield f"lace-{side}-{name}", [F, E, arc, order, *merges]


def cases():
    sector = Sector(Q(1, 5), Q(2, 9), Q(".53"), order=13)
    ledger(sector)
    X, Z = b.marks(13), sector.Z
    for h, psi, s, price in ((11, Q(5, 11), 7, PAID), (9, sector.L, 5, BASE)):
        F = sector.cost(X, [list(range(h))], price)
        for name, E in directed(X, h, psi, 1, s, [0], [h], frequency=2):
            yield f"ring-{h}-{name}", X, Z, [F, E]
    for h in (0, 7, 8):
        cycles = [list(range(5))]
        if h:
            cycles.append(list(range(5, 5+h)))
        F = sector.cost(X, cycles, PAID if h else BASE)
        for name, E in projected(X, 5, 1, sector.R, [5, 12] if h == 7 else [5]):
            yield f"five-{h}-{name}", X, Z, [F, E]
    for h, j in CUTS:
        for name, forms in ratios(X, sector, h, j):
            yield f"ratio-{h}-{j}-{name}", X, Z, forms
    for name, forms in two_squares(X, sector):
        yield "squares-"+name, X, Z, forms
    for name, forms in pentagons(X, sector):
        yield name, X, Z, forms


if __name__ == "__main__":
    table = json.loads((HERE / "thirteen.json").read_bytes())
    total = 0
    for name, X, Z, forms in cases():
        total += b.check(X, Z, forms, table.pop(name))
    assert not table and total == 265*172
    print("PASS (5,9) at 13: 33 winner partitions, 265 rows,", total, "strict checks")
