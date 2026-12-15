"""The (6,11) sector at eleven: exact selector, pentagon disks and prices."""
from collections import Counter
import json
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import balance as b
from balance import Q, combine, disk
from rings import Sector, cap, directed, wave
from verify import partitions


BASE = Q(".12")


def ledger(sector):
    rates = sector.rates({(6, 1), (7, 1), (11, 2)})
    counts = Counter()
    for part in partitions(11, 11):
        h, *tail = part
        if h not in (6, 7, 11):
            assert not set(tail).intersection((6, 7, 11))
            continue
        if tail == [5]:
            assert h == 6
            counts[6, 5] += 1
        else:
            assert all(min(rates[j]) > BASE for j in tail)
            counts[h,] += 1
    assert counts == {(11,): 1, (7,): 5, (6,): 6, (6, 5): 1}


def cases():
    sector = Sector(Q(1, 6), Q(2, 11), Q(".78"), order=11)
    ledger(sector)
    X, Z = b.marks(11), sector.Z
    F = sector.cost(X, [list(range(7))], BASE)
    yield "seven", X, Z, [F]
    for h, psi, k, s in ((11, sector.L, 2, 6), (6, sector.R, 1, 2)):
        F = sector.cost(X, [list(range(h))], BASE)
        arrivals = [] if h == 11 else [6]
        for name, E in directed(X, h, psi, 1, s, [0], arrivals, frequency=k):
            yield f"ring-{h}-{name}", X, Z, [F, E]

    F = sector.cost(X, [list(range(6)), list(range(6, 11))], 0)
    w, p = wave(X, 6, 1), wave(X[6:], 5, 1)
    cuts = [Q(j, 100) for j in (60, 72, 90, 115)]
    low = cap(w, p, cuts[0])
    for name, E in directed(X, 6, sector.R, 1, 2, [0], [6], frequency=1):
        yield "low-"+name, X, Z, [F, E, low]
    for l, r in zip(cuts, cuts[1:]):
        yield f"middle-{int(100*l)}", X, Z, [F, disk(w, p, l, r, 0, Q(1, 30))]
    yield "high", X, Z, [F, combine((-1, cap(w, p, cuts[-1])))]


if __name__ == "__main__":
    table = json.loads((HERE / "sixths11.json").read_bytes())
    total = 0
    for name, X, Z, forms in cases():
        total += b.check(X, Z, forms, table.pop(name))
    assert not table and total == 34*124
    print("PASS (6,11) at 11: 13 winning partitions, 34 rows,", total, "strict checks")
