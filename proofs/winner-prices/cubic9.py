"""Exact (3,7) at nine: competing cycles without a tenth label."""
from collections import Counter
import json
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import balance as b
from balance import Q
from cubic10 import BASE, paired
from rings import Sector, directed, projected
from triple import comparisons, cover, defects
from verify import partitions


CHEAP = Q(".10")


def ledger(sector):
    assert (sector.L, sector.l, sector.R, sector.r) == (Q(5, 9), Q(1, 9), Q(5, 7), Q(1, 7))
    modes = {(3, 1), (6, 2), (7, 2), (9, 3)}
    rates = sector.rates(modes)
    assert min(*rates[1], *rates[2]) > BASE > CHEAP
    assert min(rates[5]) > CHEAP
    counts = Counter()
    for part in partitions(9, 9):
        if not any(h in part for h, _ in modes):
            continue
        retained = tuple(h for h in part if h not in (1, 2, 5))
        if 5 in part:
            assert retained == (3,)
        counts[retained] += 1
    assert counts == {(3,): 5, (4, 3): 2, (6,): 2, (7,): 2, (9,): 1,
                      (3, 3): 2, (6, 3): 1, (3, 3, 3): 1}


def cases():
    sector = Sector(Q(2, 7), Q(1, 3), Q(".68"), order=9)
    ledger(sector)
    X, Z, psi = b.marks(9), sector.Z, sector.L
    for h in (3, 6, 9):
        F = sector.cost(X, [list(range(h))], CHEAP if h == 3 else BASE)
        for name, H in projected(X, h, 1, psi, [h] if h < 9 else [], period=3):
            yield f"single-{h}-{name}", X, Z, [F, H]
    F = sector.cost(X, [[0, 1, 2], [3, 4, 5, 6]], BASE)
    for name, H in projected(X, 3, 1, psi, [3, 7], period=3):
        yield "square-"+name, X, Z, [F, H]
    F = sector.cost(X, [list(range(7))], BASE)
    for name, H in directed(X, 7, sector.R, 1, 5, [0], [7], frequency=2):
        yield "seven-"+name, X, Z, [F, H]
    F = sector.cost(X, [[0, 1, 2], [3, 4, 5], [6, 7, 8]], 0)
    for k, rows in enumerate((5, 5, 10, 2, 9, 7)):
        tests = list(comparisons(X, k))
        edges = list(defects(X, k, psi))
        assert len(edges) == rows
        for name, H in edges:
            yield f"triple-{k}-{name}", X, Z, [F, H, *tests]
    for r in (1, 2):
        for name, forms in paired(X, sector, r):
            yield name, X, Z, forms


if __name__ == "__main__":
    leaves, deepest = cover()
    print("PASS coefficient cover:", leaves, "leaves, minimum half-width 1/"+str(deepest))
    table = json.loads((HERE / "cubic9.json").read_bytes())
    total = 0
    for name, X, Z, forms in cases():
        total += b.check(X, Z, forms, table.pop(name))
    assert not table and total == 116*84
    print("PASS (3,7) at 9: 16 winning partitions, 116 rows,", total, "strict checks")
