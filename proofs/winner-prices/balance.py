"""Exact physical row/column prices and the order-ten (2,9) cover."""
from math import isqrt
from pathlib import Path
import json
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import verify as v
from verify import Q, add, conj, cos, mul, real, scale, unit


SCALE = 10**8
LIMIT = 10**6 * SCALE


def linear(*terms):
    return [(sum(a*z[0] for (a, _), z in zip(terms, column)),
             sum(a*z[1] for (a, _), z in zip(terms, column)))
            for column in zip(*(row for _, row in terms), strict=True)]


def times(z, row):
    return [mul(z, w) for w in row]


def combine(*terms):
    return [linear(*[(a, K[i]) for a, K in terms]) for i in range(len(terms[0][1]))]


def her(u, w):
    # Hermitian part of u* w for two row vectors.
    return [[scale(add(mul(conj(a), d), mul(conj(b), c)), Q(1, 2))
             for c, d in zip(u, w, strict=True)] for a, b in zip(u, w, strict=True)]


def marks(n):
    return [[real(Q(int(i == j) if i < n-1 else -1)) for j in range(n-1)]
            for i in range(n)]


def corners(n):
    M, e = n-n % 2, n-1+n % 2
    c, s = unit(Q(1, M))
    D, t = unit(Q(1, e))
    assert s > Q(1, 4)
    return [(-D, t), (-D, (1-D)*c/s), real(Q(-1))]


def winner(X, cycles):
    n = len(X)
    assert sorted(i for cycle in cycles for i in cycle) == list(range(n))
    u = unit(Q(1, n-n % 2))
    return combine(*[(1, her(X[i], linear((u[0], X[i]), (1, times(u, X[j])))))
                     for cycle in cycles for i, j in zip(cycle, cycle[1:]+cycle[:1])])


def defects(X, h):
    n = len(X)
    assert h == n-1+n % 2
    adjacent = [her(X[i], X[(i+1) % h]) for i in range(h)]
    potentials = [combine(*[((-1)**k * Q(1, 2), adjacent[(i+k) % h]) for k in range(h)])
                  for i in range(h)]
    potentials.extend(combine((Q(1, 2), her(x, x))) for x in X[h:])
    D = cos(Q(1, h))
    gap = combine(*[(D, her(x, x)) for x in X], *[(2, A) for A in potentials])
    for j in [0, *range(2, h//2+1), *range(h, n)]:
        E = combine((1, her(X[0], X[j])), (-1, potentials[0]), (-1, potentials[j]))
        yield j, E, gap


def invroot(k):
    return Q(isqrt(10**48 // k), 10**24)


def wave(X, h):
    r = h//2
    return linear(*[(invroot(h), times(unit(Q(-2*i*r, h)), X[i])) for i in range(h)])


def disk(b, z, lo, hi, center, width):
    assert 0 <= lo <= hi <= 3 and 0 <= width <= Q(1, 4)
    p = times(unit(-center), z)
    return combine((1, her(z, z)), (lo*hi, her(b, b)), (-(lo+hi)/cos(width), her(b, p)))


def cases10():
    X = marks(10)
    Z = corners(10)
    F = winner(X, [list(range(9)), [9]])
    for j, E, G in defects(X, 9):
        yield f"edge-{j}", X, Z, [F, combine((1, E), (Q(1, 10), G))]

    F = winner(X, [list(range(7)), [7, 8], [9]])
    b = wave(X, 7)
    z = linear((invroot(2), X[7]), (-invroot(2), X[8]))
    bounds = [0, 30, 43, 54, 66, 83, 160]
    for l, r in zip(bounds, bounds[1:]):
        for side in ([0] if l == 0 or r == 160 else [-1, 1]):
            R = disk(b, z, Q(l, 100), Q(r, 100), Q(side, 28), Q(1 if side else 2, 28))
            yield f"pair-{l}-{r}-{side}", X, Z, [F, R]


def check(X, Z, forms, data):
    n, m = len(X), len(X)-1
    assert 1 <= m <= 12 and all(len(row) == m for row in X)
    assert type(data) is list and all(type(k) is int and abs(k) <= LIMIT for k in data)
    it = iter(data)

    def get():
        return Q(next(it), SCALE)

    def vector():
        return [(get(), get()) for _ in range(m)]

    def matrix():
        H = [[None]*m for _ in range(m)]
        for i in range(m):
            H[i][i] = real(get())
            for j in range(i+1, m):
                H[i][j] = get(), get()
                H[j][i] = conj(H[i][j])
        return H

    def test(*base):
        weights = [get() for _ in forms]
        assert min(weights) >= 0
        v.positive(combine(*base, *((a, H) for a, H in zip(weights, forms) if a)))

    W = [vector() for _ in X]
    A, B = [matrix() for _ in X], [matrix() for _ in X]
    for i in range(n):
        for j in range(n):
            test((1, A[i]), (1, B[j]), (-1, her(W[i], X[j])))
    total = combine(*[(1, H) for H in A+B])
    for z in Z:
        test((-1, total), *[(1, her(w, times(z, x))) for w, x in zip(W, X, strict=True)])
    assert next(it, None) is None
    return n*n+len(Z)


def prerequisites10():
    old = json.loads((HERE / "prices.json").read_bytes())
    v.check(v.ROWS["10-7"], old["10-7"])
    live = []
    for part in v.partitions(10, 10):
        modes = [(j, k) for j in part for k in range(j)
                 if Q(2, 5) < Q(k, j) < Q(1, 2)]
        if modes:
            assert modes == [(part[0], part[0]//2)]
            if v.classify(10, part[0], part[1:]) != "excluded":
                live.append(part)
    assert live == [(9, 1), (7, 2, 1)]
    rates = v.costs(10, 7)
    assert rates[3] >= -Q(".040") and min(rates[:3]+rates[4:]) >= Q(".22")
    assert unit(Q(1, 10))[1]+v.ERR < Q(".31")
    assert (1+Q(40, 220))*Q(131, 69) < Q("1.60")**2


if __name__ == "__main__":
    prerequisites10()
    table = json.loads((HERE / "edge10.json").read_bytes())
    count = 0
    for name, X, Z, forms in cases10():
        count += check(X, Z, forms, table.pop(name))
        print("PASS", name)
    assert not table and count == 15*103
    print("PASS (2,9) at 10: 5 defects, 10 disks,", count, "strict checks plus 10-7")
