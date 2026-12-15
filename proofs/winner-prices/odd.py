"""Exact opposite-matching and physical price cover for (2,9) at nine."""
from itertools import pairwise
import json
from math import factorial
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

sys.path.insert(0, str(Path(__file__).resolve().parent))
import balance as b
from balance import Q, combine, disk, her, v
from order12 import alt, diff, double_disks, merges


def matchings(labels):
    if not labels:
        yield ()
        return
    i, *tail = labels
    yield from matchings(tail)
    for r, j in enumerate(tail):
        for rest in matchings(tail[:r]+tail[r+1:]):
            yield ((i, j), *rest)


def representatives(n, h):
    assert n % 2 and n-h in (0, 2)
    counts = [0]*(n//2+1)
    seen = set()
    for pairs in matchings(range(n)):
        k = len(pairs)
        if not k:
            continue
        counts[k] += 1
        if pairs in seen:
            continue
        orbit = set()
        for r in range(h):
            ring = [(i+r) % h for i in range(h)]
            for tail in ([()] if n == h else [(h, h+1), (h+1, h)]):
                p = [*ring, *tail]
                orbit.add(tuple(sorted((min(p[i], p[j]), max(p[i], p[j])) for i, j in pairs)))
        assert pairs in orbit and seen.isdisjoint(orbit)
        seen.update(orbit)
        yield min(orbit)
    for k in range(1, n//2+1):
        assert counts[k] == factorial(n)//(2**k*factorial(k)*factorial(n-2*k))
    assert len(seen) == sum(counts)


def opposite(n, pairs):
    # Physical matrix: a swap on each pair, and -C I + (1+C) J/l
    # on the union of all remaining odd cycles. Then center by X.
    l = n-2*len(pairs)
    D, C = v.cos(Q(1, n)), v.cos(Q(1, l))
    H = [[Q(0)]*n for _ in range(n)]
    unused = set(range(n))
    for i, j in pairs:
        unused.remove(i)
        unused.remove(j)
        H[i][i] = H[j][j] = D
        H[i][j] = H[j][i] = Q(1)
    for i in unused:
        for j in unused:
            H[i][j] = (1+C)/l
        H[i][i] += D-C
    return [[v.real(H[i][j]-H[i][-1]-H[-1][j]+H[-1][-1]) for j in range(n-1)]
            for i in range(n-1)]


def radius(n, h, A, k, bound):
    f = v.costs(n-1, h)
    a = -f.pop(h//2)
    assert a > 0 and min(f) > 0
    u = b.invroot(h)+v.ERR
    assert A > u and (A/u-1)**2 > a*sum(1/g for g in f)
    c = v.cos(Q(1, n-1))-v.ERR
    assert 0 < c < 1 and 0 < k <= n-h <= (n-1)//2
    assert k*A*A < (bound*c**(n-h))**2


def ring_pair(X, h, cap):
    n = len(X)
    cycles = [list(range(h))]
    if h == n:
        return cycles, b.winner(X, cycles), None
    assert h == n-2
    cycles.append([h, h+1])
    wave, p = b.wave(X, h), alt(X, h, 2)
    T = combine((1, her(p, p)), (-cap**2, her(wave, wave)))
    return cycles, b.winner(X, cycles), T


def costs(n, h, T):
    for pairs in representatives(n, h):
        G = opposite(n, pairs)
        if (h, h+1) in pairs:
            a = Q("1.0001")-v.cos(Q(1, n))
            assert a > v.ERR
            yield pairs, G, combine((1, G), (a, T))
        else:
            yield pairs, G, G


def splits9(pairs, cap):
    if pairs == ((0, 1),):
        bounds = [0, Q(".40"), cap]
    elif pairs == ((0, 1), (2, 3), (4, 5), (7, 8)):
        bounds = [0, cap]
    else:
        return
    for l, r in pairwise(bounds):
        for side in (-1, 1):
            yield l, r, Q(side, 4), Q(1, 4)


def matched(X, h, cap, weights, excluded, splits, counts, survivors):
    n = len(X)
    cycles, F, T = ring_pair(X, h, cap)
    extra = list(merges(X, cycles, F, excluded))
    census, live = [0]*(n//2), [0]*(n//2)
    assert type(weights) is list
    for i, ((pairs, G, K), t) in enumerate(zip(costs(n, h, T), weights, strict=True)):
        census[len(pairs)-1] += 1
        assert type(t) is int and 0 <= t < 100
        if t:
            v.positive(combine((t, F), (100-t, K)))
            continue
        live[len(pairs)-1] += 1
        name = f"match-{h}-{i}"
        if h == n:
            yield name, [F, G]
            continue
        if pairs == ((h, h+1),):
            # The lone shared pair leaves both pair sign and ring rotation free.
            jump = her(alt(X, h, 2), b.times(v.unit(Q(1, n-1)), diff(X[0], X[h+1])))
            yield f"jump-{h}", [F, jump, G, T, *extra]
            continue
        boxes = list(splits(pairs, cap))
        if not boxes:
            yield name, [F, G, T, *extra]
            continue
        assert all(j < h or (i, j) == (h, h+1) for i, j in pairs)
        for j, box in enumerate(boxes):
            R = disk(b.wave(X, h), alt(X, h, 2), *box)
            yield f"split-{h}-{i}-{j}", [F, R, G, T, *extra]
    assert census == counts and live == survivors, (census, live)


def ledger(n, excluded, old_names):
    old = json.loads((b.HERE / "prices.json").read_bytes())
    for name in old_names:
        v.check(v.ROWS[name], old[name])
    for part in v.partitions(n, n):
        modes = [(j, k) for j in part for k in range(j)
                 if Q(1, 2)-Q(1, n-1) < Q(k, j) < Q(1, 2)]
        if not modes:
            continue
        h = part[0]
        assert modes == [(h, h//2)]
        if part in excluded:
            continue
        if part[-2:] == (1, 1):
            paired = tuple(sorted((*part[:-2], 2), reverse=True))
            if paired in excluded:
                excluded.add(part)
                continue
        assert f"{n-1}-{h}" in old_names and v.classify(n, h, part[1:]) == "excluded"


CAP9 = Q(".76")


def cases9(table):
    X = b.marks(9)
    excluded = set()
    yield from matched(X, 9, CAP9, table.pop("mix-9"), excluded, splits9,
                       [4, 42, 142, 105], [2, 4, 3, 10])
    excluded.add((9,))

    cycles, F, _ = ring_pair(X, 7, CAP9)
    high = Q("1.16")
    radius(9, 7, Q(".699"), 2, high)
    R = disk(b.wave(X, 7), alt(X, 7, 2), CAP9, high, 0, Q(1, 14))
    yield "high-7", [F, R, *merges(X, cycles, F, excluded)]
    yield from matched(X, 7, CAP9, table.pop("mix-7"), excluded, splits9,
                       [5, 36, 105, 75], [2, 7, 6, 9])
    excluded.add((7, 2))

    F = b.winner(X, [list(range(5)), list(range(5, 9))])
    wave, eps = b.wave(X, 5), Q(1, 10)
    bounds = [0, 35, 75, 124, 185]
    radius(9, 5, Q(".665"), 4, Q(bounds[-1], 100))
    for l, r in pairwise(bounds):
        R = disk(wave, alt(X, 5, 4), Q(l, 100), Q(r, 100), 0, eps)
        yield f"four-{l}", [F, R]
    excluded.add((5, 4))

    cycles = [list(range(5)), [5, 6], [7, 8]]
    F = b.winner(X, cycles)
    extra = list(merges(X, cycles, F, excluded))
    bounds = [0, 30, 65, 130]
    radius(9, 5, Q(".665"), 2, Q(bounds[-1], 100))
    for name, disks in double_disks(wave, alt(X, 5, 2), alt(X, 7, 2), eps, bounds):
        yield name, [F, *disks, *extra]
    excluded.add((5, 2, 2))
    ledger(9, excluded, ["8-5", "8-7"])


if __name__ == "__main__":
    table = json.loads((b.HERE / "edge9.json").read_bytes())
    count = 0
    for name, forms in cases9(table):
        count += b.check(b.marks(9), b.corners(9), forms, table.pop(name))
        print("PASS", name, flush=True)
    assert not table and count == 67*84
    print("PASS (2,9) at 9: 471 spectral,", count, "strict price checks plus 8-5,8-7")
