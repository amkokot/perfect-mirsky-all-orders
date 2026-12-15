"""Exact replay of the common-vector winner prices. Standard library only."""
from fractions import Fraction as Q
from functools import cache
import json
from math import factorial
from pathlib import Path
from typing import NamedTuple

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")


class Row(NamedTuple):
    M: int
    e: int
    h: int
    b: Q
    g: Q = Q(0)
    exceptions: int = 0
    singleton: Q = Q(0)


ROWS = {
    "8-5": Row(8, 9, 5, Q(".317")),
    "8-7": Row(8, 9, 7, Q("1.847")),
    "10-7": Row(10, 9, 7, Q(".449")),
    "12-7": Row(12, 11, 7, Q(".138")),
    "12-9": Row(12, 11, 9, Q(".517")),
    "two-9": Row(10, 11, 9, Q("1.902"), Q(".068")),
    "two-11": Row(12, 13, 11, Q("1.931"), Q(".120")),
    "mixed": Row(12, 11, 7, Q(".517"), Q(".10514"), 2),
    "end-9": Row(10, 9, 9, Q(0), singleton=Q(".320")),
    "end-11": Row(12, 11, 11, Q(0), singleton=Q(".300")),
}
SCALE = 10**8
PI = Q(3141592653589793238462643, 10**24)
ERR = Q(1, 10**22)


def atan_inv(n):
    return sum(Q((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(24))


assert 16*Q(1, 49*5**49) + 4*Q(1, 49*239**49) < Q("1e-26")
assert abs(PI-16*atan_inv(5)+4*atan_inv(239)) < Q("1e-24")
assert Q("3.142")**50/factorial(50) < Q("1e-30")


@cache
def cos(t):
    x = ((t+1) % 2-1)*PI
    y = sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(25))
    return Q(round(y*10**24), 10**24)


@cache
def unit(t):
    return cos(t), cos(Q(1, 2)-t)


def real(x):
    return x, Q(0)


def conj(x):
    return x[0], -x[1]


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def scale(x, a):
    return x[0]*a, x[1]*a


def mul(x, y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def positive(H):
    # Gaussian-integer leading minors, as in stopped-angular-cuts/verify1216.py.
    n = len(H)
    assert 1 <= n <= 12
    s = 10**12
    a = [[round(z[0]*s) for z in row] for row in H]
    b = [[round(z[1]*s) for z in row] for row in H]
    for i in range(n):
        assert H[i][i][1] == 0
        a[i][i] -= s//10**5
    den = 1
    for k in range(n):
        pivot = a[k][k]
        assert pivot > 0 and b[k][k] == 0, ("failed pivot", k)
        for i in range(k+1, n):
            x, y = a[k][i], b[k][i]
            for j in range(i, n):
                z, t = a[k][j], b[k][j]
                a[i][j], r = divmod(pivot*a[i][j]-x*z-y*t, den)
                b[i][j], u = divmod(pivot*b[i][j]-x*t+y*z, den)
                assert r == u == 0
        den = pivot


def check(row, data):
    M, e, h, b, g, extra, T = row
    assert type(data) is list and all(type(k) is int and abs(k) <= 1000*SCALE for k in data)
    it = iter(data)

    def get(signed=False):
        k = next(it)
        assert signed or k >= 0
        return Q(k, SCALE)

    L = 1-Q(1, M)
    c, D = cos(Q(1, M)), cos(Q(1, e))
    I = range(h)
    F = [h*(c-cos(Q(2*i, h)-L)) for i in I]
    p, q = [get() for _ in I], [get() for _ in I]
    assert p[h//2] == 1
    w = [add(real(-p[i]), scale(unit(-L), q[i])) for i in I]
    fee = get() if extra else Q(0)

    def zero(d):
        return [[real(Q(0)) for _ in range(d)] for _ in range(d)]

    A, B = zero(h), zero(h)
    for i in I:
        a = get(True)
        A[i][i] = real(a)
        B[i][i] = real(D*p[i]+c*q[i]+fee*extra*F[i]/h-a)
        for j in range(i+1, h):
            for H in (A, B):
                H[i][j] = get(True), get(True)
                H[j][i] = conj(H[i][j])

    def U(k):
        return unit(Q(2*(k % h), h))

    for l in range(h+2+bool(extra)):
        # Shifts 0..h-1, inactive row, ordinary column, exceptional column.
        ext = l > h and not T
        H = zero(h+int(ext))
        if T:
            alpha = get()
            weights = [get() for _ in I]
            constant = h*h*(2*c*alpha-sum(weights))
            weights = [T*T*x for x in weights]
        elif g:
            weights = [get() for _ in I]
            alpha, constant = sum(weights), Q(0)
            weights = [g*x for x in weights]
        else:
            alpha, constant, weights = get(), Q(0), []
        if ext:
            beta = get()
            alpha += beta
            if l == h+2:
                alpha -= fee
            H[h][h] = real(beta*(g if l == h+2 else b))
            for i in I:
                H[i][h] = scale(w[i], Q(-1, 2))
        for i in I:
            for j in range(i, h):
                if l < h:
                    score = add(mul(w[i], U(l*j)), conj(mul(w[j], U(l*i))))
                    entry = add(add(A[i][j], mul(B[i][j], U(l*(j-i)))), scale(score, Q(-1, 2)))
                elif l == h:
                    entry = B[i][j]
                else:
                    entry = A[i][j]
                    if T and i == 0:
                        entry = add(entry, scale(conj(w[j]), Q(h, 2)))
                        if j == 0:
                            entry = add(entry, scale(w[i], Q(h, 2)))
                if i == j:
                    entry = add(entry, real(alpha*F[i]+(constant if i == 0 else 0)))
                for a, weight in enumerate(weights):
                    entry = add(entry, scale(U(a*(j-i)), weight))
                H[i][j] = entry
        positive(H)
    assert next(it, None) is None
    return h+2+bool(extra)


def costs(M, j):
    L = 1-Q(1, M)
    return [cos(Q(1, M))-cos(Q(2*k, j)-L)-2*ERR for k in range(j)]


def harmonic(M, j):
    rates = costs(M, j)
    assert min(rates) > 0
    return j/sum(1/r for r in rates)


def partitions(n, cap):
    if n == 0:
        yield ()
    for j in range(min(n, cap), 0, -1):
        for tail in partitions(n-j, j):
            yield (j,)+tail


def classify(n, h, tail):
    M, e = n-n%2, n-1+n%2
    if h == e:
        if not tail:
            return "open"
        r = ROWS[f"end-{h}"]
        assert tail == (1,) and (r.M, r.e, r.h) == (M, e, h) and r.singleton
        assert r.singleton <= (Q(".364") if n == 10 else Q(".368"))
        return "small singleton"
    if all(j % 2 for j in tail):
        if h == e-2 and n % 2 and n >= 11:
            r = ROWS[f"two-{h}"]
            T = Q(".190") if n == 11 else Q(".250")
            assert tail == (1, 1) and 2*(cos(Q(1, M))-ERR)*T*T >= r.g
            verdict = "small penultimate"
        else:
            r = ROWS[f"{M}-{h}"]
            assert r.g == 0
            verdict = "excluded"
        assert (r.M, r.h) == (M, h) and r.e <= e and not r.exceptions and not r.singleton
        assert all(harmonic(M, j) >= r.b for j in tail)
        return verdict
    if (n, h, tail) == (12, 7, (3, 2)):
        r = ROWS["mixed"]
        assert (r.M, r.e, r.h, r.exceptions) == (M, e, h, 2)
        assert harmonic(M, 3) >= r.b and min(costs(M, 3))*3*Q(".368")**2 >= r.g
        assert harmonic(M, 3)*Q(".475")**2 >= -h*min(costs(M, h))
        return "small triple"
    if n % 2 == 0:
        assert 1 in tail
        T = Q(".364") if n == 10 else (Q(".360") if h == 9 else Q(".236"))
        assert 2*(cos(Q(1, M))-ERR)*n*T*T/(n-1) >= -h*min(costs(M, h))
        return "small fixed point"
    return "open"


def ledger():
    for n in range(9, 14):
        M = n-n%2
        counts = {}
        for part in partitions(n, n):
            wins = [(j, k) for j in part for k in range(j)
                    if abs((Q(2*k, j)+Q(1, M)) % 2-1) < Q(1, M)]
            if not wins:
                continue
            h = part[0]
            assert wins == [(h, h//2)] and h % 2 and 2*h > M
            verdict = classify(n, h, part[1:])
            counts[verdict] = counts.get(verdict, 0)+1
        if n % 2 == 0:
            assert "open" not in counts and "small penultimate" not in counts
        print("order", n, counts)


if __name__ == "__main__":
    table = json.loads(Path(__file__).with_name("prices.json").read_bytes())
    assert table.keys() == ROWS.keys()
    total = 0
    for key, row in ROWS.items():
        count = check(row, table[key])
        print("PASS", key, count)
        total += count
    ledger()
    print("PASS", len(ROWS), "rows,", total, "strict matrix checks; no whole sector claimed")
