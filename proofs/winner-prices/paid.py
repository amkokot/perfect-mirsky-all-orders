"""Exact scalar Fourier tests and obstructions in WAVE.txt. No price packets."""
from collections import Counter
from functools import cache
from math import gcd
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

sys.path.insert(0, str(Path(__file__).resolve().parent))
from composition import pairs
from entry import Bound, cell
from farey import changes, excess
from verify import Q, cos, unit


N = 10**14


def grid(x):
    return round(N*x)


@cache
def roots(h):
    return tuple(tuple(map(grid, unit(Q(2*k, h)))) for k in range(h))


def rates(h, normal, height):
    a, b = map(grid, normal)
    c = grid(height)
    assert (a or b) and c > 1
    return [c-(a*x+b*y)//N-8 for x, y in roots(h)]


@cache
def defects(h):
    """Normalized squared coefficients, columns 0,2,...,h-1. Error < 1 grid unit."""
    assert 4 <= h <= 43
    t = Q(1, h)
    c = cos(t)
    s = [cos(Q(1, 2)-l*t) for l in range(h)]
    cols = (0, *range(2, h))
    adj = tuple(grid(4*(1-cos(2*l*t))/(1-cos(4*t))) for l in cols)
    phases = [cos(i*t) for i in range(2*h)]

    def outside(j, l):
        a, b = s[l], s[1]
        num = a*a+b*b-2*a*b*phases[(2*j-1)*(l-1) % (2*h)]
        return grid(num/(c*s[l-1])**2)

    return adj, tuple(tuple(outside(j, l) for l in cols) for j in range(h))


@cache
def tail(h, r):
    return grid(Q(h, r)/cos(Q(1, h))**2)


def check(h, k, fees):
    n = len(fees)-1
    assert 2*h > n >= h >= 4 and 0 < k < h and gcd(k, h) == 1
    assert len(fees[h]) == h and all(len(fees[r]) == r for r in range(1, n-h+1))
    alpha = -fees[h][k]
    assert alpha > 16

    def inverse(g):
        assert g > 0
        return (N*N+g-1)//g

    inv = [inverse(fees[h][k*l % h]) for l in range(h) if l != 1]
    adj, outer = defects(h)
    assert adj[0] == 0 and min(adj[1:]) > 0 and len(outer) == h

    def norm(row):
        assert min(row) >= 0
        return sum((x+1)*y for x, y in zip(row, inv, strict=True))

    inside = alpha*norm(adj)
    outside = 0
    if h < n:
        fee = max((tail(h, r)+1)*sum(map(inverse, fees[r])) for r in range(1, n-h+1))
        outside = alpha*(max(map(norm, outer))+fee)
    assert max(inside, outside) < N**3, (n, h, k, inside, outside)
    return inside, outside


def collars():
    scores = []
    small = ((2, 185, 994), (5, 548, 858), (2, 239, 800),
             (8, 985, 760), (5, 992, 628), (8, 995, 626))
    for h in range(4, 44):
        start = len(scores)
        for k in range(1, (h+1)//2):
            if gcd(k, h) != 1:
                continue
            r = pow(k, -1, h)
            # Last tail length before either neighbor changes, then the final one.
            for m in (r-1, h-r-1, h-1):
                if not m or h+m < 6:
                    continue
                L, R = r+h*(r <= m), h-r+h*(h-r <= m)
                assert m < min(L, R) and L+R in (h, 2*h, 3*h)
                x, y = Q(1, h*L), Q(1, h*R)
                w = cos(Q(1, h))**2 if L+R == h else Q(1)
                if h < 6:
                    w = Q(2, 5) if h+m == 6 else Q(3, 4)
                u = unit(Q(2*k, h)+y-x)
                C = (1-w)*cos(x-y)+w*cos(x+y)
                fees = [[]]+[rates(j, u, C) if j <= m or j == h else []
                             for j in range(1, h+m+1)]
                scores.append(check(h, k, fees))
        if h <= 9:
            count, inside, outside = small[h-4]
            assert len(scores)-start == count
            assert all(1000*i < inside*N**3 and 1000*o < outside*N**3
                       for i, o in scores[start:])
    assert len(scores) == 830
    print("PASS long-root collars: 30 maximal tails + 800 controls; ratios below",
          *(f"{1+max(x)//(N**3//10**6)}/1000000" for x in zip(*scores)))


def positive():
    proved = set()
    tests = 0
    for d in range(7, 28):
        e = d+1
        n = e if d < 12 else min(28, 2*d-4)
        t = Q(70 if d < 12 else 43 if d == 12 else 45 if d == 13 else 48, 100)
        u = tuple(t*x+(1-t)*y for x, y in zip(unit(Q(1, d)), unit(Q(3, e))))
        C = t*cos(Q(1, d))+(1-t)*cos(Q(1, e))
        fees = [[]]+[rates(h, u, C) for h in range(1, n+1)]
        before = tests
        for h in range(1, n+1):
            for k, g in enumerate(fees[h]):
                if g <= 0:
                    check(h, k, fees)
                    tests += 1
        assert tests > before
        proved.update((j, d, e) for j in range(e, n+1))
    assert tests == 102 and len(proved) == 121
    print("PASS 21 whole-sector tests:", tests, "waves cover 121 incidences by padding")
    return proved


@cache
def universal(h):
    """Necessary support points: inverse residue and equal split of an outside defect."""
    c = cos(Q(1, h))
    g = 1-cos(Q(2, h))
    norm = 1+4*c*c-4*c*cos(Q(2*((h+1)//2)-1, h))
    assert norm > 1
    a, b = c*c/(4*(h+1)), c*c/(4*norm)
    adj, outer = [], []
    for k in range(1, h):
        if gcd(h, k) != 1:
            continue
        r = pow(k, -1, h)
        q = 1-g/(r*(h-r))
        X, Y = unit(Q(2*k, h)), unit(Q(4*k, h))
        adj.append(tuple(grid(q*x) for x in X))
        outer.append(tuple(grid((x+a*z+b*y)/(1+a+b)) for x, y, z in zip(X, Y, (1, 0))))
    return adj, outer


def points(n):
    for h in range(1, n+1):
        if 2*h <= n:
            yield from roots(h)
        else:
            adj, outer = universal(h)
            yield from adj
            if h < n:
                yield from outer


def bend(n, d, e):
    x = Q(-pow(e, -1, d) % d, d)
    y = x+Q(1, d*e)
    if changes(n, d, e):
        _, old, _, _, kept, _ = cell(n, d, e)
        t, s = old[1]
        assert (t, s) in kept
    else:
        A, B = Bound(*excess(e, x)), Bound(*excess(n//d*d, y))
        t = A/(A+B)
        s = B*t
    assert t.hi-t.lo < Q(1, 10*N) and s.hi-s.lo < Q(1, 10*N)
    return tuple(grid(((1-t.lo)*a+t.lo*b)/(1+s.lo)) for a, b in zip(unit(2*x), unit(2*y)))


def bracket(z, polygon):
    """Try to put z strictly inside a triangle with 0 and two support points."""
    x, y = z
    ends = [None, None]
    for p, q in polygon:
        a, b = x*(p-x)+y*(q-y), x*q-y*p
        if abs(b) <= 20*N:
            continue
        i = int(b > 0)
        old = ends[i]
        if old is None or a*old[1] > old[0]*abs(b):
            ends[i] = (a, abs(b), p-x, q-y)
    left, right = ends
    assert left and right
    area = left[2]*right[3]-left[3]*right[2]
    return area > 20*N, (Q(right[0], right[1])-Q(left[0], left[1]))/2


def refine(n, z, slope):
    """Propose extra simplex witnesses. Only their rounded triangle matters."""
    x, y = z
    s, t = slope.as_integer_ratio()

    def gap(p):
        a, b = p
        return t*(x*(x-a)+y*(y-b))+s*(x*b-y*a)

    for h in range(n//2+1, n+1):
        for k, root in enumerate(roots(h)):
            if gcd(h, k) != 1 or gap(root) >= 0:
                continue
            head = [roots(h)[k*l % h] for l in range(h) if l != 1]
            adj, outer = defects(h)
            for r in range(n-h+1):
                P = head+list(roots(r)) if r else head
                costs = list(map(gap, P))
                if min(costs) <= 0:
                    continue
                top = N*max(costs)
                inv = [top//c for c in costs]
                for row in outer if r else (adj,):
                    coeff = row+(tail(h, r),)*r if r else row
                    D = [max(0, c-1) for c in coeff]
                    base = sum(a*b for a, b in zip(D, inv, strict=True))**2
                    mass = [N*a*b*b for a, b in zip(D, inv)]
                    if not base or max(mass[1:h-1]) > base:
                        continue
                    yield tuple(round(Q(base*v+sum(a*b for a, b in zip(mass, col)),
                                        base+sum(mass))) for v, col in zip(root, zip(*P)))


def census(proved):
    total = Counter()
    for n in range(6, 80):
        polygon = list(points(n))
        for d, e in pairs(n):
            event = changes(n, d, e)
            if n > 28 and not event:
                continue
            if (n, d, e) in proved:
                assert not event
                total["paid"] += 1
                continue
            z = bend(n, d, e)
            covered, slope = bracket(z, polygon)
            if not covered:
                assert not event and n <= 28
                assert bracket(z, polygon+list(refine(n, z, slope)))[0], (n, d, e)
                total["refined"] += 1
            if n <= 28:
                total["blocked"] += 1
            if event:
                total["lower" if n <= 28 else "higher"] += 1
    assert total == dict(paid=121, blocked=1079, refined=66, lower=252, higher=1880), total
    print("PASS 6..28: 121 paid, 1079 obstructed (66 refined);",
          "all 252+1880 terminal bends at 6..79 obstructed for this test only")


if __name__ == "__main__":
    if sys.argv[1:]:
        raise SystemExit("Usage: paid.py")
    collars()
    census(positive())
