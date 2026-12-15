"""Exact replay for (2,11) at twelve, including the winner elimination order."""
from itertools import combinations, pairwise
import json
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

sys.path.insert(0, str(Path(__file__).resolve().parent))
import balance as b
from balance import Q, combine, disk, her, invroot, linear, unit, v


def diff(x, y):
    return linear((1, x), (-1, y))


def endpoint(X):
    F = b.winner(X, [list(range(11)), [11]])
    discounts = {0: 0, 2: 0, 3: Q(3, 8), 4: 0, 5: 0, 11: Q(3, 25)}
    assert 2*(discounts[3]+discounts[11]) < 1

    def third(i):
        return her(diff(X[i], X[i+2]), diff(X[i+3], X[i+1]))

    for j, E, G in b.defects(X, 11):
        yield f"edge-{j}", [F, combine((1, E), (discounts[j], G))]
        if j == 3:
            assert E == third(0)
            for k in range(1, 6):
                yield f"edge-3-and-{k}", [F, E, third(k)]


def alt(X, start, length):
    assert length in (2, 4)
    return linear(*[((-1)**i*invroot(length), X[start+i]) for i in range(length)])


def merges(X, cycles, F, excluded):
    # Swap the two successors. The new cycle has the combined length.
    u = unit(Q(1, len(X)-len(X) % 2))
    for a, c in combinations(cycles, 2):
        if len(a) == 1 or len(c) == 1:
            continue
        lengths = [len(d) for d in cycles if d != a and d != c]
        assert tuple(sorted([*lengths, len(a)+len(c)], reverse=True)) in excluded
        for i, j in zip(a, a[1:]+a[:1]):
            for k, l in zip(c, c[1:]+c[:1]):
                change = her(diff(X[i], X[k]), b.times(u, diff(X[j], X[l])))
                yield combine((-1, F), (1, change))


def radius_guard(h, even_count, k, bound):
    f = v.costs(12, h)
    a = -f.pop(h//2)
    assert a > 0 and min(f) > 0
    A = Q(".530") if h == 7 else Q(".564")
    u = invroot(h)+v.ERR
    assert A > u and (A/u-1)**2 > a*sum(1/g for g in f)
    assert all(A*A > a/v.harmonic(12, j) for j in (1, 3))
    c = v.cos(Q(1, 12))-v.ERR
    assert 0 < c < 1 and even_count <= 4
    assert k*A*A < (bound*c**even_count)**2


def neutral(X, lengths, excluded):
    h, k, *tail = lengths
    cycles, start = [], 0
    for size in lengths:
        cycles.append(list(range(start, start+size)))
        start += size
    F = b.winner(X, cycles)
    wave, p = b.wave(X, h), alt(X, h, k)
    extra = list(merges(X, cycles, F, excluded)) if h == 9 or tail == [2, 1] else []
    eps = Q(1, 2*h)
    if tail != [2, 1]:
        bounds = [0, 18, 26, 33, 41, 54, 70, 87] if h == 9 else [0, 35, 72, 124]
        radius_guard(h, k, k, Q(bounds[-1], 100))
        for l, r in pairwise(bounds):
            R = disk(wave, p, Q(l, 100), Q(r, 100), 0, eps)
            yield f"single-{h}-{k}-{l}-{r}", [F, R, *extra]
        return

    assert lengths == (7, 2, 2, 1)
    q = alt(X, 9, 2)
    bounds = [0, 30, 55, 87]
    radius_guard(7, 4, 2, Q(bounds[-1], 100))
    for name, disks in double_disks(wave, p, q, eps, bounds):
        yield name, [F, *disks, *extra]


def double_disks(wave, p, q, eps, bounds):
    order = combine((1, her(q, q)), (-1, her(p, p)))
    for l, r in pairwise(bounds):
        R = disk(wave, p, Q(l, 100), Q(r, 100), 0, eps)
        if l == 0:
            yield "double-small", [R, order]
            continue
        for u, w in pairwise(bounds):
            if u >= r:
                break
            name = f"double-{l}-{u}"
            if u == 0:
                S = combine((1, her(q, q)), (-Q(w, 100)**2, her(wave, wave)))
                yield name, [R, S, order]
            else:
                for j in range(4):
                    S = disk(wave, q, Q(u, 100), Q(w, 100), Q(2*j-3, 8), Q(1, 8))
                    yield f"{name}-{j}", [R, S, order]


def cases12():
    X, Z = b.marks(12), b.corners(12)
    for name, forms in endpoint(X):
        yield name, X, Z, forms
    excluded = {(11, 1)}
    for lengths in [(7, 2, 3), (7, 4, 1), (9, 2, 1), (7, 2, 2, 1)]:
        for name, forms in neutral(X, lengths, excluded):
            yield name, X, Z, forms
        excluded.add(tuple(sorted(lengths, reverse=True)))
    assert (7, 2, 2, 1) in excluded
    excluded.add((7, 2, 1, 1, 1))  # Pair two singletons without increasing cost.
    for part in v.partitions(12, 12):
        modes = [(j, k) for j in part for k in range(j) if Q(5, 12) < Q(k, j) < Q(1, 2)]
        if modes and part not in excluded:
            assert modes == [(part[0], part[0]//2)] and part[0] in (7, 9)
            assert v.classify(12, part[0], part[1:]) == "excluded"


if __name__ == "__main__":
    old = json.loads((b.HERE / "prices.json").read_bytes())
    for name in ("12-7", "12-9"):
        v.check(v.ROWS[name], old[name])
    table = json.loads((b.HERE / "edge12.json").read_bytes())
    count = 0
    for name, X, Z, forms in cases12():
        count += b.check(X, Z, forms, table.pop(name))
        print("PASS", name, flush=True)
    assert not table and count == 39*147
    print("PASS (2,11) at 12: 11 endpoint, 13 single, 15 double,", count, "strict checks plus 12-7,12-9")
