"""Exact replay of both fourth-root sectors at order eleven."""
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


PAID = Q(".86")
REST = Q(".07")


def ledger(sector, other, rate):
    rates = sector.rates({(4, 1), (8, 2), (9, 2), (11, 3)})
    h = 20-other
    for z in sector.Z:
        assert mul(unit(Q(-5, h)), z)[0]-cos(Q(1, h)) > Q(".009")
    counts = Counter()
    for part in partitions(11, 11):
        rest = list(part)
        if rest[0] in (8, 9, 11):
            active = (rest.pop(0),)
        elif 4 in rest:
            rest.remove(4)
            active = (4,)
            if rest[0] in (4, 5, 7):
                active += (rest.pop(0),)
        else:
            continue
        price = {(4,): REST, (4, 4): rate, (8,): rate}.get(active, PAID)
        assert all(min(rates[j]) > price for j in rest)
        counts[active] += 1
    assert counts == {(11,): 1, (9,): 2, (8,): 3, (4,): 9,
                      (4, 5): 2, (4, 7): 1, (4, 4): 3}
    assert PAID > rate and min(rates[1]+rates[2]+rates[3][::2]) > PAID


def square(X, psi, arrivals):
    return projected(X, 4, 1, psi, arrivals, period=4)


def secondary(X, sector, psi, other, h):
    F = sector.cost(X, [list(range(4)), list(range(4, 4+h))], PAID)
    arrivals = [4, 9] if h == 5 else [4]
    if other == 11 and h == 5:
        for name, E in square(X, psi, arrivals):
            yield name, [F, E]
        return
    cuts = [85, 110, 150] if other == 9 else [90, 112, 140, 170]
    w, p = wave(X, 4, 1), wave(X[4:], h, 1 if h == 5 else 2)
    small = cap(w, p, Q(cuts[0], 100))
    for name, E in square(X, psi, arrivals):
        yield "low-"+name, [F, E, small]
    for l, r in zip(cuts, cuts[1:]):
        yield f"mid-{l}", [F, disk(w, p, Q(l, 100), Q(r, 100), 0, Q(1, 4*h))]
    yield "high", [F, combine((-1, cap(w, p, Q(cuts[-1], 100))))]


def two_squares(X, sector, psi, rate, shift):
    A, B = list(range(4)), list(range(4, 8))
    w, p = wave(X, 4, 1), wave(X[4:], 4, 1)
    lo = Q(".75")
    merges = aligned_merges(X, sector, A, B, rate)
    F = sector.cost(X, [A, B], rate)
    small = cap(w, p, lo)
    for name, E in square(X, psi, [4, 8]):
        yield "low-"+name, [F, E, small, *merges]

    # All three partitions of the remaining labels pay this same projector.
    q = wave(X[8:], 3, 1)
    F = combine((1, sector.cost(X, [A, B], PAID)), (rate-PAID, her(q, q)))
    order = cap(w, p, 1)
    aligned = disk(w, p, lo, 1, 0, Q(".10"))
    for copy, Y in enumerate((X, X[4:8]+X[:4]+X[8:])):
        for name, E in projected(Y, 8, 1, psi, [8], period=4):
            yield f"fuse-{copy}-{name}", [F, E, aligned, order, *merges]
    for side in (-1, 1):
        arc = disk(w, p, lo, 1, side*Q(".175"), Q(".075"))
        Y = X.copy()
        for i in range(4):
            Y[2*i] = X[i]
            Y[(2*i+side) % 8] = X[4+i]
        for name, E in directed(Y, 8, psi, 2, shift, [0, 1], [8], frequency=1):
            yield f"lace-{side}-{name}", [F, E, arc, order, *merges]


def cases(other):
    if other == 9:
        sector = Sector(Q(2, 9), Q(1, 4), Q(".42"), order=11)
        psi, rate, shift = sector.L, Q(".131"), 1
    else:
        assert other == 11
        sector = Sector(Q(1, 4), Q(3, 11), Q(".80"), order=11)
        psi, rate, shift = sector.R, Q(".124"), 3
    ledger(sector, other, rate)
    X, Z = b.marks(11), sector.Z
    for h, k, s in ((9, 2, 6), (11, 3, 8)):
        F = sector.cost(X, [list(range(h))], PAID)
        for name, E in directed(X, h, Q(5, h), 1, s, [0], [9] if h == 9 else [], frequency=k):
            yield f"ring-{h}-{name}", X, Z, [F, E]
    for h, price in ((8, rate), (4, REST)):
        F = sector.cost(X, [list(range(h))], price)
        for name, E in projected(X, h, 1, psi, [h], period=4):
            yield f"single-{h}-{name}", X, Z, [F, E]
    for h in (5, 7):
        for name, forms in secondary(X, sector, psi, other, h):
            yield f"weak-{h}-{name}", X, Z, forms
    for name, forms in two_squares(X, sector, psi, rate, shift):
        yield "two-"+name, X, Z, forms


if __name__ == "__main__":
    for other, rows in ((9, 144), (11, 142)):
        table = json.loads((HERE / f"fourths{other}.json").read_bytes())
        total = 0
        for name, X, Z, forms in cases(other):
            total += b.check(X, Z, forms, table.pop(name))
        assert not table and total == rows*124
        print(f"PASS (4,{other}) at 11: 21 winner partitions, {rows} rows, {total} strict checks")
