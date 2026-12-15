"""Actual (6,7) at eleven, including the extra eleven-gon projection."""
from collections import Counter
import json
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import balance as b
from balance import Q, combine, cos, disk, mul, unit
from rings import Sector, cap, directed, wave
from verify import partitions


BASE = Q(".298")
FIVE = [Q(j, 100) for j in (57, 62, 68, 77, 87, 100, 115)]
ELEVEN = [Q(j, 100) for j in (25, 40, 60, 90)]


def ledger(sector):
    rates = sector.rates({(h, 1) for h in range(6, 11)} | {(11, 2)})
    assert rates[11][2]+ELEVEN[-1]**2*rates[11][1] > Q(".0006")
    for h in (8, 9, 10):
        for z in sector.Z:
            assert mul(unit(Q(-3, h)), z)[0]-cos(Q(1, h)) > Q(".013")
    counts = Counter()
    for part in partitions(11, 11):
        h, *tail = part
        if h < 6:
            continue
        keep = tail.pop(0) if tail and tail[0] >= 4 else 0
        assert all(min(rates[j]) > BASE for j in tail)
        counts[h, keep] += 1
    assert counts == {(6, 0): 5, (6, 4): 1, (6, 5): 1, (7, 0): 4, (7, 4): 1,
                      (8, 0): 3, (9, 0): 2, (10, 0): 1, (11, 0): 1}


def bands(X, sector, h, cuts):
    if h == 6:
        F = sector.cost(X, [list(range(6)), list(range(6, 11))], 0)
        w, p = wave(X, 6, 1), wave(X[6:], 5, 1)
        psi, k, s, arrivals, width = sector.L, 1, 0, [6], Q(1, 30)
    else:
        assert h == 11
        F = sector.cost(X, [list(range(11))], 0)
        w, p = wave(X, 11, 2), wave(X, 11, 1)
        psi, k, s, arrivals, width = Q(3, 11), 2, 6, [], Q(1, 11)
    low = cap(w, p, cuts[0])
    for name, E in directed(X, h, psi, 1, s, [0], arrivals, frequency=k):
        yield "low-"+name, [F, E, low]
    for l, r in zip(cuts, cuts[1:]):
        yield f"mid-{int(100*l)}", [F, disk(w, p, l, r, 0, width)]
    if h == 6:
        yield "high", [F, combine((-1, cap(w, p, cuts[-1])))]


def cases():
    sector = Sector(Q(1, 7), Q(1, 6), Q(".56"), order=11)
    ledger(sector)
    X, Z = b.marks(11), sector.Z
    for h in range(6, 11):
        psi, s = (sector.L, 0) if h == 6 else (Q(3, h), 2)
        for extra in ((0, 4) if h <= 7 else (0,)):
            cycles, arrivals = [list(range(h))], [h]
            if extra:
                cycles.append(list(range(h, h+4)))
                if h+4 < 11:
                    arrivals.append(h+4)
            F = sector.cost(X, cycles, BASE)
            for name, E in directed(X, h, psi, 1, s, [0], arrivals, frequency=1):
                yield f"ring-{h}-{extra}-{name}", X, Z, [F, E]
    for h, cuts in ((6, FIVE), (11, ELEVEN)):
        for name, forms in bands(X, sector, h, cuts):
            yield f"band-{h}-{name}", X, Z, forms


if __name__ == "__main__":
    table = json.loads((HERE / "sixths7.json").read_bytes())
    total = 0
    for name, X, Z, forms in cases():
        total += b.check(X, Z, forms, table.pop(name))
    assert not table and total == 127*124
    print("PASS (6,7) at 11: 19 winning partitions, 127 rows,", total, "strict checks")
