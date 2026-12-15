"""Physical prices on the centered basis. See PAPER.txt, Appendix B."""
from math import lcm
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

import balance as b


def positive(values, m):
    # Packed upper triangle in units of 10^-12, components rounded down.
    R = [[0]*m for _ in range(m)]
    I = [[0]*m for _ in range(m)]
    it = iter(values)
    for i in range(m):
        R[i][i] = next(it) - 10**7 - 2*m
        for j in range(i+1, m):
            R[i][j], I[i][j] = next(it), next(it)
    assert next(it, None) is None
    for k in reversed(range(m)):
        pivot = R[k][k]
        assert pivot > 0, ("failed Schur lower bound", k)
        for i in range(k):
            x, y = R[i][k], I[i][k]
            # Rounding the outer product costs <2 per complex entry.
            R[i][i] -= (x*x+y*y)//pivot + 2*k
            for j in range(i+1, k):
                u, v = R[j][k], I[j][k]
                R[i][j] -= (x*u+y*v)//pivot
                I[i][j] -= (y*u-x*v)//pivot


def check(X, Z, forms, data):
    n, m, k = len(X), len(X)-1, len(forms)
    assert 1 <= m <= 12 and X == b.marks(n) and b.SCALE == 10**8
    assert len(Z) in (3, 4) and 1 <= k <= 100
    assert type(data) is list and all(type(t) is int and abs(t) <= b.LIMIT for t in data)
    start = 2*n*m
    pos = start+2*n*m*m
    assert len(data) == pos+(n*n+len(Z))*k and min(data[pos:]) >= 0
    W = [[data[i:i+2] for i in range(r, r+2*m, 2)] for r in range(0, start, 2*m)]
    prices = [data[r:r+m*m] for r in range(start, pos, m*m)]
    fields = [(i, j, t) for i in range(m) for j in range(i, m) for t in range(1+(i != j))]
    for H in forms:
        assert len(H) == m and all(len(row) == m for row in H)
        assert all(H[i][j] == b.conj(H[j][i]) for i in range(m) for j in range(i+1))

    # Clear one common denominator for the hypotheses and the vertices.
    D = lcm(*(H[i][j][t].denominator for H in forms for i, j, t in fields),
            *(q.denominator for z in Z for q in z))

    def lift(q):
        return q.numerator*(D//q.denominator)

    tests = [[2*lift(H[i][j][t]) for i, j, t in fields] for H in forms]

    def certify(M):
        nonlocal pos
        for t, H in zip(data[pos:pos+k], tests, strict=True):
            if t:
                M = [x+t*y for x, y in zip(M, H, strict=True)]
        pos += k
        # M is in units of 1/(2*D*10^8), with the 2 from Her.
        positive((5000*x//D for x in M), m)

    for r, w in enumerate(W):
        for s in range(n):
            x = [-1]*m if s == m else [int(s == j) for j in range(m)]
            M = [2*(a+c) for a, c in zip(prices[r], prices[n+s], strict=True)]
            for a, (i, j, t) in enumerate(fields):
                M[a] -= x[i]*w[j][t]+(-1 if t else 1)*x[j]*w[i][t]
            certify([D*v for v in M])

    # (W* X)_ij = conjugate(W_ji - W_mi) in zero-based indices.
    U = [[(W[j][i][0]-W[m][i][0], W[m][i][1]-W[j][i][1])
          for j in range(m)] for i in range(m)]
    total = [-2*D*sum(col) for col in zip(*prices, strict=True)]
    for z in Z:
        re, im = map(lift, z)
        M = total.copy()
        for a, (i, j, t) in enumerate(fields):
            x, y = U[i][j]
            u, v = U[j][i]
            M[a] += re*(y-v)+im*(x-u) if t else re*(x+u)-im*(y+v)
        certify(M)
    assert pos == len(data)
    return n*n+len(Z)
