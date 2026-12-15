"""Exact (3,8) at ten: weighted two- and three-wave covers."""
from collections import Counter
import json
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import balance as b
from balance import Q, combine, cos, disk, her, linear, times, unit
from rings import Sector, cap, directed, projected, wave
from thirds import copies, doubled
from triple import comparisons, cover, defects
from verify import ERR, partitions


CHEAP, BASE, FIXED = Q(".15"), Q(".33"), Q("1.50")
PSI = Q(7, 9)


def ledger(sector):
    assert (sector.L, sector.l, sector.R, sector.r) == (Q(5, 8), Q(1, 8), PSI, Q(1, 9))
    modes = {(3, 1), (6, 2), (8, 3), (9, 3)}
    rates = sector.rates(modes)
    assert min(rates[1]) > FIXED and min(rates[2]) > BASE
    assert rates[4][1] > CHEAP and min(rates[4][:1]+rates[4][2:]) > BASE
    counts = Counter()
    for part in partitions(10, 10):
        if not any(h in part for h, _ in modes):
            continue
        retained = tuple(h for h in part if h == 3 or h > 4)
        counts[retained] += 1
    assert counts == {(3,): 6, (6,): 4, (9,): 1, (8,): 2, (5, 3): 2,
                      (7, 3): 1, (3, 3): 4, (6, 3): 1, (3, 3, 3): 1}


def elementary(X, sector):
    for h in (3, 6, 9):
        F = sector.cost(X, [list(range(h))], FIXED if h == 9 else CHEAP)
        for name, H in projected(X, h, 1, PSI, [h], period=3):
            yield f"single-{h}-{name}", [F, H]
    F = sector.cost(X, [list(range(8))], BASE)
    for name, H in directed(X, 8, sector.L, 1, 6, [0], [8], frequency=3):
        yield "oct-"+name, [F, H]
    A = [0, 1, 2]
    F = sector.cost(X, [A, list(range(3, 10))], 0)
    for name, H in projected(X, 3, 1, PSI, [3], period=3):
        yield "seven-"+name, [F, H]
    F = sector.cost(X, [A, list(range(3, 8))], BASE)
    w, p = wave(X, 3, 1), wave(X[3:], 5, 2)
    lo, hi = Q("1.12"), Q("1.80")
    small = cap(w, p, lo)
    for name, H in projected(X, 3, 1, PSI, [3, 8], period=3):
        yield "five-low-"+name, [F, H, small]
    yield "five-mid", [F, disk(w, p, lo, hi, 0, Q(1, 15))]
    yield "five-high", [F, combine((-1, cap(w, p, hi)))]


def pair_weights(r):
    assert r in (1, 2)
    if r == 1:
        weights, split = (61, 61, 89, 89), Q(1, 6)
    else:
        weights, split = (54, 84, 84, 91), Q(".21")
    a, b0, c, d = (Q(v, 100) for v in weights)
    assert 0 < 1-b0 < a < 1 and 0 < split < Q(1, 3)
    for x in (1-b0, a):
        for angle, threshold in ((split, c), (Q(1, 3)-split, d)):
            u = cos(angle)-ERR
            gap = (1+r)*threshold-x-r*(1-x)
            assert u > 0 and 4*r*x*(1-x)*u*u > max(0, gap)**2
    return [a, b0, c, d, c, d, c, d]


def pair_forms(X, r):
    weights = pair_weights(r)
    w, p = wave(X, 3, 1), wave(X[3:], 3*r, r)
    energies = [her(w, w), her(p, p)]
    mass = combine((1, energies[0]), (1, energies[1]))
    for j in range(6):
        v = linear((1, w), (r*b.invroot(r), times(unit(Q(-j, 3)), p)))
        energies.append(combine((Q(1, 1+r), her(v, v))))
    for k in ((0, 2, 3) if r == 1 else (0, 1, 2, 3)):
        tests = [combine((weights[k], mass), (-1, energies[k]))]
        for i, E in enumerate(energies):
            if i != k:
                tests.append(combine((1/weights[i], E), (-1/weights[k], energies[k])))
        yield k, tests


def pair_defects(X, r, k, psi=PSI):
    h = 3+3*r
    tail = [h] if h < len(X) else []
    if k == 0:
        yield from projected(X, 3, 1, psi, [3, *tail], period=3)
    elif k == 1:
        assert r == 2
        yield from projected(X[3:9]+X[:3]+X[9:], 6, 1, psi, [6, *tail], period=3)
    elif k == 2:
        yield from copies(X, h, psi, tail, [0] if r == 1 else [0, 3])
    else:
        assert k == 3
        if r == 1:
            Y = [X[j] for j in (0, 3, 1, 4, 2, 5)]+X[6:]
            s = 1 if psi == Q(5, 9) else 3
            yield from directed(Y, 6, psi, 2, s, [0], tail, frequency=1, support=9)
        else:
            yield from doubled(X, psi, 1)


def paired(X, sector, r):
    assert sector.order == len(X) in (9, 10)
    psi = sector.L if sector.order == 9 else sector.R
    assert psi == (Q(5, 9) if sector.order == 9 else PSI)
    A, B = [0, 1, 2], list(range(3, 3+3*r))
    splits = []
    if r == 1:
        counts = (8, 0, 5, 10)
        F = sector.cost(X, [A, B], BASE)
        if sector.order == 10:
            p = wave(X[6:], 4, 1)
            F = combine((1, F), (CHEAP-BASE, her(p, p)))
    else:
        counts = (5, 5, 4, 9) if sector.order == 9 else (8, 8, 10, 21)
        F = sector.cost(X, [A, B], FIXED)
        # The three consecutive bisections have already been excluded.
        for i in range(3):
            L = B[i:]+B[:i]
            splits.append(combine((-1, sector.cost(X, [A, L[:3], L[3:]], FIXED))))
    for k, tests in pair_forms(X, r):
        edges = list(pair_defects(X, r, k, psi))
        assert len(edges) == counts[k]
        for name, H in edges:
            yield f"pair-{r}-{k}-{name}", [F, H, *tests, *(splits if k == 3 else [])]


def cases():
    sector = Sector(Q(1, 3), Q(3, 8), Q(".46"), order=10)
    ledger(sector)
    X, Z = b.marks(10), sector.Z
    for name, forms in elementary(X, sector):
        yield name, X, Z, forms
    F = sector.cost(X, [[0, 1, 2], [3, 4, 5], [6, 7, 8]], FIXED)
    for k, rows in enumerate((8, 8, 16, 5, 21, 16)):
        tests = list(comparisons(X, k))
        edges = list(defects(X, k, PSI))
        assert len(edges) == rows
        for name, H in edges:
            yield f"triple-{k}-{name}", X, Z, [F, H, *tests]
    for r in (1, 2):
        for name, forms in paired(X, sector, r):
            yield name, X, Z, forms


if __name__ == "__main__":
    leaves, deepest = cover()
    print("PASS coefficient cover:", leaves, "leaves, minimum half-width 1/"+str(deepest))
    table = json.loads((HERE / "cubic10.json").read_bytes())
    total = 0
    for name, X, Z, forms in cases():
        total += b.check(X, Z, forms, table.pop(name))
    assert not table and total == 188*103
    print("PASS (3,8) at 10: 22 winning partitions, 188 rows,", total, "strict checks")
