"""Actual (5,6) at nine: clip with Pi_9 and select Pi_9/Pi_6."""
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
from rings import Sector, cap, crossing, directed, wave
from verify import partitions


SMALL, PAIR = Q(".39"), Q(".48")
FOUR = [Q(i, 1000) for i in (525, 605, 700, 820, 940)]
NINE = [Q(i, 100) for i in (32, 45, 59, 75)]


def geometry():
    sector = Sector(Q(1, 6), Q(1, 5), Q(".90"), order=9)
    a, vertex, c = sector.Z
    L, l, R, r = sector.L, sector.l, sector.R, sector.r
    N, n = Q(1, 3), Q(1, 9)

    def excess(z):
        return mul(unit(-N), z)[0]-cos(n)

    assert min(excess(a), excess(c)) > Q(".038") and excess(vertex) < Q("-.004")
    sector.Z = [a, crossing(N, n, R, r, Q(".49")), crossing(L, l, N, n, Q(".40")), c]
    sector.select(N, n, R, r)
    return sector


def ledger(sector):
    assert sector.order == 9 and len(sector.Z) == 4
    modes = {(5, 1), (6, 1), (7, 1), (8, 1), (9, 2)}
    rates = sector.rates(modes)
    assert rates[5][1]+FOUR[-1]**2*rates[4][1] > Q(".003")
    assert rates[9][2]+NINE[-1]**2*rates[9][1] > Q(".0006")
    for h in (7, 8):
        for z in sector.Z:
            assert mul(unit(Q(-3, h)), z)[0]-cos(Q(1, h)) > Q(".021")
    counts = Counter()
    for h, *tail in partitions(9, 9):
        if h < 5:
            continue
        if tail in ([4], [3]):
            counts[h, tail[0]] += 1
        else:
            assert all(min(rates[j]) > (SMALL if h == 5 else PAIR) for j in tail)
            counts[h, 0] += 1
    assert counts == {(5, 0): 4, (5, 4): 1, (6, 0): 2, (6, 3): 1,
                      (7, 0): 2, (8, 0): 1, (9, 0): 1}


def cases():
    sector = geometry()
    ledger(sector)
    X, Z = b.marks(9), sector.Z
    for h, keep in ((5, 0), (5, 4), (6, 0), (6, 3), (7, 0), (8, 0), (9, 0)):
        cycles = [list(range(h))]
        if keep:
            cycles.append(list(range(h, 9)))
        F = sector.cost(X, cycles, SMALL if h == 5 else PAIR)
        psi, k, s = (Q(1, 5), 1, 0) if h == 5 else (Q(3, h), 1, 2)
        prefix = f"{h}-{keep}-"
        small = []
        if keep == 4 or h == 9:
            if h == 9:
                k, s = 2, 5
                p, cuts, width = wave(X, 9, 1), NINE, Q(1, 9)
            else:
                p, cuts, width = wave(X[5:], 4, 1), FOUR, Q(1, 20)
            w = wave(X, h, k)
            small = [cap(w, p, cuts[0])]
            for lo, hi in zip(cuts, cuts[1:]):
                K = disk(w, p, lo, hi, 0, width)
                yield prefix+f"band-{int(1000*lo)}", X, Z, [F, K]
        arrivals = [h] if h < 9 else []
        for name, E in directed(X, h, psi, 1, s, [0], arrivals, frequency=k):
            yield prefix+name, X, Z, [F, E, *small]


if __name__ == "__main__":
    table = json.loads((HERE / "clipped9.json").read_bytes())
    total = 0
    for name, X, Z, forms in cases():
        total += b.check(X, Z, forms, table.pop(name))
    assert not table and total == 76*85
    print("PASS (5,6) at 9: 12 winning partitions, 76 rows, 6460 strict checks")
