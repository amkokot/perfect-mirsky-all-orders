"""Exact common-vector proofs for ordinary Perfect--Mirsky, starting at six."""
import argparse
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, pairwise, permutations, product
import json
from math import gcd
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import balance as b
from balance import combine, disk, her, linear, times
from rings import Sector, cap, crossing, directed, projected, wave
from verify import ERR, Q, cos, mul, partitions, positive, unit


# Thousandths on the left polygon; the remainder goes to the clip, if
# present, and otherwise to the right polygon.
SELECT = {
    (6, 4, 5): 585, (6, 3, 4): 200, (6, 3, 5): 610, (6, 2, 5): 0,
    (7, 4, 5): 210, (7, 4, 7): 70, (7, 3, 5): 0, (7, 2, 7): 0,
    (8, 7, 8): 400, (8, 6, 7): 400, (8, 5, 6): 590, (8, 4, 5): 0,
    (8, 4, 7): 500, (8, 3, 7): 680, (8, 3, 8): 180, (8, 5, 8): 760,
    (8, 5, 7): 400, (8, 2, 7): 0,
    (9, 8, 9): 400, (9, 7, 8): 400, (9, 6, 7): 400, (9, 5, 6): 100,
    (9, 5, 9): 0, (9, 4, 9): 720, (9, 4, 7): 510, (9, 3, 7): 0,
    (9, 3, 8): 1000, (9, 5, 8): 750, (9, 5, 7): 250, (9, 7, 9): 420,
    (9, 2, 9): 0,
    (10, 6, 7): 470, (10, 7, 8): 470, (10, 7, 9): 470,
    (10, 7, 10): 300, (10, 8, 9): 470, (10, 9, 10): 470,
    (10, 2, 9): 0, (10, 4, 7): 436, (10, 4, 9): 720,
    (10, 5, 6): 0, (10, 5, 7): 1000, (10, 5, 8): 320, (10, 5, 9): 500,
    (10, 3, 8): 540, (10, 3, 10): 700,
}
TEN = ("long10", "short10", "third10")


def distance(t):
    return abs((t+1) % 2-1)


class Cell(Sector):
    def support(self, m, active=1):
        # An active list cannot contain any of the padded fixed points.
        assert 3 <= m <= self.order and 1 <= active <= self.order
        j = int(m*self.left)
        assert self.right*m <= j+1
        psi = Q(2*j+1, m)
        if any(active <= n < m for n in self.orders):
            assert self.key == (9, 5, 7) and (active, m) == (3, 9)
            assert min(mul(unit(-psi), z)[0]-cos(Q(1, m)) for z in self.Z) > Q(".005")
        return psi

    def __init__(self, orders, left, right, a, c, clip):
        self.orders, self.order = orders, max(orders)
        self.left, self.right = left, right
        self.key = (self.order, *sorted((left.denominator, right.denominator)))
        self.t = Q(SELECT[self.key], 1000)
        assert 0 <= self.t <= 1
        assert self.support(c) < left+right < self.support(a)
        assert self.support(a) == 2*left+Q(1, a)
        assert self.support(c) == 2*right-Q(1, c)

        def cross(i, j):
            return crossing(self.support(j), Q(1, j), self.support(i), Q(1, i), Q(".30"))

        x, y, z = unit(2*left), cross(a, c), unit(2*right)
        self.Z = [x, y, z]
        if clip:
            normal = unit(-self.support(clip))
            u, v, w = [mul(normal, p)[0]-cos(Q(1, clip)) for p in self.Z]
            assert min(u, w, -v) > Q(".001")
            self.Z = [x, cross(a, clip), cross(clip, c), z]
        j = clip or c
        self.select(self.support(a), Q(1, a), self.support(j), Q(1, j))
        self.lower = {}
        for h in range(1, self.order+1):
            for k in range(h):
                l, r = Q(2*k, h)-self.L, Q(2*k, h)-self.R
                if (not self.t or distance(l) == self.l) and (self.t == 1 or distance(r) == self.r):
                    self.lower[h, k] = Q(0)
                else:
                    g = self.height-self.t*cos(l)-(1-self.t)*cos(r)
                    assert abs(g) > 2*ERR
                    self.lower[h, k] = g-2*ERR


def intervals(n, count):
    rays = sorted({Q(i, j) for j in range(2, n+1) for i in range(1, j//2+1)})
    assert rays[0] == Q(1, n) and rays[-1] == Q(1, 2) and len(rays) == count+1
    for left, right in pairwise(rays):
        d, e = left.denominator, right.denominator
        assert d*right.numerator-e*left.numerator == 1 and d+e > n
        yield left, right, d, e


def cells(nine=False):
    groups = defaultdict(list)
    for n, count in ((6, 5), (7, 8), (8, 10), (9, 13)):
        if n == 9 and not nine:
            break
        for left, right, d, e in intervals(n, count):
            clip = 7 if n == 7 and {d, e} in ({4, 5}, {3, 5}) else None
            if n == 9 and {d, e} == {5, 6}:
                clip = 9
            groups[left, right, n//d*d, n//e*e, clip].append(n)
    assert len(groups) == (26 if nine else 18)
    result = [Cell(orders, *geometry) for geometry, orders in groups.items() if (9 in orders) == nine]
    keys = {key for key in SELECT if key[0] <= 9 and (key[0] == 9) == nine}
    assert len(result) == len(keys) and {s.key for s in result} == keys
    return sorted(result, key=lambda s: s.key)


def defects(s, X, h, k, tail):
    q = h//gcd(h, k)
    m = s.order//q*q
    psi = s.support(m, h)
    arrivals = []
    pos = h
    for i, size in enumerate(tail):
        if not i or size != tail[i-1]:
            arrivals.append(pos)
        pos += size
    assert pos == len(X) and tuple(sorted(tail, reverse=True)) == tail
    if h == q == m:
        r, t = [j for j in range(h) if distance(Q(2*j*k, h)-psi) == Q(1, m)]
        assert gcd(t-r, h) == 1
        yield from directed(X, h, psi, r, t, [0], arrivals, frequency=k)
    else:
        assert distance(Q(2*k, h)-psi) == Q(1, m)
        for name, E in projected(X, h, k*q//h, psi, arrivals, period=q):
            yield name, combine((b.invroot(h), E))


def paired(s, X, q, k, tail):
    assert q in (3, 4, 5) and s.order//q == 2 and gcd(k, q) == 1
    a, c = Q(".61"), Q(".89")
    assert a*(1-a)*Q(3, 4) > (c-Q(1, 2))**2
    w, p = wave(X, q, k), wave(X[q:], q, k)
    energies = [her(w, w), her(p, p)]
    total = combine((1, energies[0]), (1, energies[1]))
    for j in range(2*q):
        v = linear((1, w), (1, times(unit(Q(-j, q)), p)))
        energies.append(combine((Q(1, 2), her(v, v))))
    weights = [a, a]+[c]*(2*q)
    # List the interlacing in phase order, not necessarily successor order.
    step = pow(k, -1, q)
    interlaced = [X[i*step % q+q*j] for i in range(q) for j in range(2)]+X[2*q:]
    for i, Y, h, frequency, rest in ((0, X, q, k, (q,)+tail),
                                     (2, X, 2*q, 2*k, tail), (3, interlaced, 2*q, 1, tail)):
        tests = [combine((weights[i], total), (-1, energies[i]))]
        tests.extend(combine((1/weights[j], E), (-1/weights[i], energies[i]))
                     for j, E in enumerate(energies) if j != i)
        for name, H in defects(s, Y, h, frequency, rest):
            yield f"pair-{i}-{name}", [H, *tests]


def swaps(s, X, cycles):
    assert s.orders == [s.order] and s.key in ((7, 2, 7), (9, 2, 9))
    P = [j for cycle in cycles for j in cycle[1:]+cycle[:1]]
    for i, j in combinations(range(len(X)), 2):
        diff = linear((1, X[i]), (-1, X[j]))
        image = linear((1, X[P[i]]), (-1, X[P[j]]))
        yield her(diff, times(s.u, linear((-1, image))))


def western(s, X, extra):
    assert s.key in ((7, 2, 7), (8, 2, 7))
    m = s.order//2*2
    assert not s.t and s.R == 1-Q(1, m) and s.r == Q(1, m)
    w, p = wave(X, 5, 2), wave(X[5:], 2, 1)
    cuts = [Q(i, 100) for i in (20, 25, 33, 45, 65, 90, 130, 188)]
    yield "low", [cap(w, p, cuts[0]), *extra]
    for j, (lo, hi) in enumerate(pairwise(cuts)):
        yield f"disk-{j}", [disk(w, p, lo, hi, 0, Q(1, 10)), *extra]
    real_mode = combine((1, her(p, p)), *[(-Q(3, 4), her(x, x)) for x in X])
    yield "high", [combine((-1, cap(w, p, cuts[-1]))), real_mode, *extra]


def heptagon(s, X, h, k, tail):
    w = wave(X, h, k)
    edges = defects(s, X, h, k, tail)
    if h == 5:
        assert k == 1 and tail == (1, 1)
        R = cap(w, wave(X[5:], 2, 1), Q(".16"))
        for name, E in edges:
            if name == "out-0-5-4":
                yield name+"-low", [E, R]
                yield name+"-high", [E, combine((-1, R))]
            else:
                yield name, [E]
        return

    if h == 7:
        assert k == 2 and not tail
        p, width = wave(X, 7, 1), Q(1, 7)
        cuts = [Q(i, 100) for i in (32, 42, 52, 62, 74, 87)]
        for name, E in edges:
            yield name, [E, cap(w, p, cuts[0])]
        other = (7, 1)
    else:
        assert h == 4 and k == 1 and tail == (3,)
        p, width = wave(X[4:], 3, 1), Q(1, 12)
        cuts = [Q(".65"), Q(".96")]
        bands = [Q(".33"), Q(".45"), cuts[0]]
        # Both rotations were used to name the defect, so cover the full circle.
        angles = [Q(i, 16) for i in (-16, -8, 0, 2, 3, 4, 6, 8, 16)]
        assert angles[0] == -1 and angles[-1] == 1
        for name, E in edges:
            if name.startswith("in-"):
                yield name, [E]
                continue
            yield name+"-low", [E, cap(w, p, bands[0])]
            for i, (lo, hi) in enumerate(pairwise(bands)):
                for j, (l, r) in enumerate(pairwise(angles)):
                    assert 0 < r-l <= Q(1, 2)
                    yield f"{name}-box-{i}-{j}", [E, disk(w, p, lo, hi, (l+r)/2, (r-l)/2)]
        other = (3, 1)
    assert s.lower[h, k]+cuts[-1]**2*s.lower[other] > 0
    for j, (lo, hi) in enumerate(pairwise(cuts)):
        yield f"free-{j}", [disk(w, p, lo, hi, 0, width)]


def companion(s, X, h, k, tail):
    # At the high end project the companion instead. Its cost may be zero.
    r = tail[0]
    assert gcd(h, k) == gcd(h, r) == 1 and r in (2, 3, 4)
    w, p = wave(X, h, k), wave(X[h:], r, 1)
    if r == 2:
        assert (h, k, tail) == (7, 3, (2, 1)) and s.lower[2, 1] == 0
        cuts = [Q(i, 100) for i in (30, 39, 48, 56, 66, 83, 120)]
    else:
        cuts = [Q(i, 1000) for i in (525, 605, 700, 790, 890, 990, 1100)]
    for name, E in defects(s, X, h, k, tail):
        yield "low-"+name, [E, cap(w, p, cuts[0])]
    for j, (lo, hi) in enumerate(pairwise(cuts)):
        if r == 2:
            for side in (-1, 1):
                yield f"half-{j}-{side}", [disk(w, p, lo, hi, Q(side, 28), Q(1, 28))]
        else:
            yield f"free-{j}", [disk(w, p, lo, hi, 0, Q(1, h*r))]
    Y = X[h:h+r]+X[:h]+X[h+r:]
    high = combine((-1, cap(w, p, cuts[-1])))
    for name, E in defects(s, Y, r, 1, (h,)+tail[1:]):
        yield "high-"+name, [E, high]


def western9(s, X, cycles, h, k, tail):
    assert k == h//2 and h in (5, 7, 9) and not s.t and s.R == Q(7, 8)
    extra = list(swaps(s, X, cycles))
    if h == 9:
        # Within the offending shift take the least defect on its rotation orbit.
        orbits = [defects(s, X[i:]+X[:i], h, k, tail) for i in range(h)]
        for (name, E), *others in zip(*orbits, strict=True):
            assert all(key == name for key, _ in others)
            yield name, [E, *extra, *(combine((1, E), (-1, H)) for _, H in others)]
        return
    if tail == (3, 1):
        for name, E in defects(s, X, h, k, tail):
            yield name, [E]
        return

    assert (h, *tail) in ((7, 2), (5, 4), (5, 2, 2))
    r = tail[0]
    w, p = wave(X, h, k), wave(X[h:], r, r//2)
    high_forms = []
    if h == 7:
        cuts = [Q(i, 100) for i in (25, 28, 31, 34, 38, 46, 54, 66, 80, 96)]
        for name, E in defects(s, X, h, k, tail):
            yield "low-"+name, [E, cap(w, p, cuts[0])]
        for i, (lo, hi) in enumerate(pairwise(cuts)):
            for j in (-1, 1):
                yield f"half-{i}-{j}", [disk(w, p, lo, hi, Q(j, 28), Q(1, 28)), *extra]
    else:
        cuts = [Q(i, 100) for i in (30, 60, 95, 145)]
        low = cap(w, p, cuts[0])
        if r == 4:
            yield "low", [low]
            for i, (lo, hi) in enumerate(pairwise(cuts)):
                yield f"free-{i}", [disk(w, p, lo, hi, 0, Q(1, 10))]
        else:
            z = wave(X[7:], 2, 1)
            order = cap(p, z, Q(1))
            yield "low", [low, order]
            for i, (lo, hi) in enumerate(pairwise(cuts)):
                first = disk(w, p, lo, hi, 0, Q(1, 10))
                second = [cap(w, z, cuts[0])]
                second.extend(disk(w, z, cuts[0], hi, Q(j, 8), Q(1, 8)) for j in (-3, -1, 1, 3))
                for j, D in enumerate(second):
                    yield f"two-{i}-{j}", [first, order, D, *extra]
            high_forms.append(order)
            assert unit(Q(1, 8))[1]+ERR < Q(".40")
            for sign in (-1, 1):
                v = linear((1, p), (sign, z))
                high_forms.append(combine((Q(1, 2), her(v, v)), *[(-Q(".70"), her(x, x)) for x in X]))
    Y = X[h:h+r]+X[:h]+X[h+r:]
    high = combine((-1, cap(w, p, cuts[-1])))
    for name, E in defects(s, Y, r, r//2, (h,)+tail[1:]):
        yield "high-"+name, [E, high, *high_forms]


def phase_cover():
    # Angles modulo cube-root rotations, in units of pi/3. The three
    # gaps, starting with the smallest, are in nondecreasing order.
    from triple import ORBITS, WEIGHTS

    angles = ((0, 0, 0), (0, 0, 1), (0, Q(2, 3), Q(4, 3)))
    leaves = deepest = 0
    for first, second, last in permutations(range(3)):
        radii = (tuple(int(i == first) for i in range(3)),
                 tuple(int(i != last) for i in range(3)), (1, 1, 1))
        tests = []
        for k, family in enumerate(ORBITS):
            for a in family:
                if a[first] < 0 or max(a) > 3 and a != (0, 2, 4):
                    continue
                if k == 4 and a != (0, 0, 3):
                    continue
                I = [i for i in range(3) if a[i] >= 0]
                cost = len(I)*WEIGHTS[k]
                assert cost > len(I)-1
                pairs = list(combinations(I, 2))
                for t in angles:
                    assert all(abs(t[i]-t[j]-Q(a[i]-a[j], 3)) <= Q(3, 2) for i, j in pairs)
                tests.append((a, I, pairs, cost))
        assert len(tests) == 8

        stack = [(angles, radii, 0)]
        while stack:
            A, R, depth = stack.pop()
            margins = []
            for a, I, pairs, cost in tests:
                row = []
                for t in A:
                    cross = [(i, j, 2*(cos((t[i]-t[j]-Q(a[i]-a[j], 3))/3)-ERR))
                             for i, j in pairs]
                    for r in R:
                        m = sum(r[i]**2 for i in I)-cost*sum(x*x for x in r)
                        m += sum(c*r[i]*r[j] for i, j, c in cross)
                        row.append(m*10**9 // 1)
                margins.append(row)
            # One common sum, not a different winning direction at each corner.
            if any(all(sum(col) > 0 for col in zip(*group))
                   for n in range(1, 5) for group in combinations_with_replacement(margins, n)):
                leaves += 1
                deepest = max(depth, deepest)
                continue
            assert depth < 24, ("uncovered pair of triangles", A, R)
            _, side, i, j = max((sum((p-q)**2 for p, q in zip(T[i], T[j])), side, i, j)
                                for side, T in enumerate((A, R)) for i, j in combinations(range(3), 2))
            T = (A, R)[side]
            mid = tuple(Q(p+q, 2) for p, q in zip(T[i], T[j]))
            for k in (i, j):
                child = T[:k]+(mid,)+T[k+1:]
                stack.append((A, child, depth+1) if side else (child, R, depth+1))
    return leaves, deepest


def cubic_waves(s, X, cycles, modes, tail):
    import cubic10
    import triple

    psi = s.support(9)
    assert psi in (Q(5, 9), Q(7, 9)) and modes[0] == (3, 1)
    if len(modes) == 3:
        assert modes == [(3, 1)]*3 and tail == (3, 3, 1)
        for k, count in enumerate((8, 8, 16, 5, 21, 16)):
            comparisons = list(triple.comparisons(X, k))
            edges = list(triple.defects(X, k, psi))
            assert len(edges) == count
            for name, H in edges:
                yield f"triple-{k}-{name}", [H, *comparisons]
        return

    A, B = cycles
    r = len(B)//3
    assert modes == [(3, 1), (3*r, r)] and r in (1, 2) and tail == (3*r,)+(1,)*(7-3*r)
    splits = []
    if r == 2:
        # Three triangles were excluded first, at this very singleton fee.
        for i in range(3):
            L = B[i:]+B[:i]
            splits.append(combine((-1, s.cost(X, [A, L[:3], L[3:]], s.lower[1, 0]))))
    counts = (8, 0, 5, 10) if r == 1 else (8, 8, 10, 21)
    for k, comparisons in cubic10.pair_forms(X, r):
        edges = list(cubic10.pair_defects(X, r, k, psi))
        assert len(edges) == counts[k]
        for name, H in edges:
            yield f"pair-{r}-{k}-{name}", [H, *comparisons, *(splits if k == 3 else [])]


def tests(s, X, cycles, modes, tail):
    h, k = modes[0]
    if s.key[:2] == (10, 3):
        if len(modes) > 1:
            yield from cubic_waves(s, X, cycles, modes, tail)
            return
        if h == 3 and tail[0] == s.key[2]-3:
            r = tail[0]
            assert r in (5, 7) and k == 1
            w, p = wave(X, 3, 1), wave(X[3:], r, 2)
            lo, hi = Q(5, 4), Q(2)
            for name, E in defects(s, X, h, k, tail):
                yield "low-"+name, [E, cap(w, p, lo)]
            yield "middle", [disk(w, p, lo, hi, 0, Q(1, 3*r))]
            yield "high", [combine((-1, cap(w, p, hi)))]
            return
    if len(modes) > 1:
        assert modes == [(h, k), (h, k)] and tail[0] == h
        yield from paired(s, X, h, k, tail[1:])
        return
    if s.order == 10 and (h, *tail) == (7, 2, 1):
        assert s.key[1:] in ((2, 9), (5, 7))
        yield from companion(s, X, h, k, tail)
        return
    if s.key == (7, 4, 5) and (h, *tail) in ((7,), (5, 1, 1), (4, 3)):
        yield from heptagon(s, X, h, k, tail)
        return
    if s.order == 9:
        weak = {(3, 7): (4, 3), (3, 8): (5, 3), (5, 7): (5, 3), (5, 6): (5, 4)}
        if tail and (h, tail[0]) == weak.get(s.key[1:]):
            yield from companion(s, X, h, k, tail)
            return
        if s.key == (9, 5, 6) and h == 9:
            assert k == 2
            w, p = wave(X, h, k), wave(X, h, 1)
            cuts = [Q(i, 100) for i in (32, 45, 59, 75)]
            assert s.lower[h, k]+cuts[-1]**2*s.lower[h, 1] > 0
            for name, E in defects(s, X, h, k, tail):
                yield "low-"+name, [E, cap(w, p, cuts[0])]
            for j, (lo, hi) in enumerate(pairwise(cuts)):
                yield f"free-{j}", [disk(w, p, lo, hi, 0, Q(1, h))]
            return
        if s.key == (9, 2, 9):
            yield from western9(s, X, cycles, h, k, tail)
            return
    extra = list(swaps(s, X, cycles)) if s.key == (7, 2, 7) else []
    if s.key[1] == 2 and 2 in tail:
        assert (h, k) == (5, 2) and tail in ((2,), (2, 1))
        yield from western(s, X, extra)
    else:
        for name, E in defects(s, X, h, k, tail):
            yield name, [E, *extra]


def long_rings(s):
    n = s.order
    X = b.marks(n)
    modes = [(h, k) for (h, k), g in s.lower.items() if g < 0]
    assert modes and len({h for h, k in modes}) == len(modes)
    for h, k in modes:
        assert 2*h > n and gcd(h, k) == 1
        tail = {(j, l): g for (j, l), g in s.lower.items() if j <= n-h}
        cheap = [mode for mode, g in tail.items() if g < Q(".10")]
        rate = min((g for mode, g in tail.items() if mode not in cheap), default=0)
        F = s.cost(X, [list(range(h))], rate)
        rest = (1,)*(n-h)
        if cheap:
            # One reserved slot; if the part is absent the discount only helps.
            (r, l), = cheap
            assert 2*r > n-h and 0 < tail[r, l] < rate
            v = wave(X[h:], r, l)
            F = combine((1, F), (tail[r, l]-rate, her(v, v)))
            rest = (r,)+(1,)*(n-h-r)
        prefix = "-".join(map(str, s.key))+f":{h}:"
        for name, E in defects(s, X, h, k, rest):
            yield prefix+name, X, s.Z, [F, E]


def templates(s):
    # Charge the freed labels at the least affordable rate in their class.
    paid = {}
    if s.order == 10:
        cutoff = Q(".08") if s.key[1] == 3 else Q(".21")
        for h in range(1, s.order+1):
            g = min(s.lower[h, k] for k in range(h))
            if g >= cutoff:
                paid[h] = g
        assert 1 in paid
        if s.key[1] == 3:
            assert set(paid) == {1, 2, 4}
    seen = set()
    for part in partitions(s.order, s.order):
        modes = [(h, k) for h in part for k in range(h) if s.lower[h, k] < 0]
        if not modes:
            continue
        if s.key == (9, 2, 9) and part.count(1) >= 2:
            # Among minimizers use one with the fewest fixed points.
            assert s.orders == [9] and s.u[0] < -ERR
            continue
        keep = tuple(h for h in part if h not in paid)
        if keep in seen:
            continue
        seen.add(keep)
        free = s.order-sum(keep)
        rate = min(g for h, g in paid.items() if h <= free) if free else 0
        yield keep, sorted(modes), free, rate


def winners(s):
    X = b.marks(s.order)
    groups = list(templates(s))
    if s.key[:2] == (10, 3):
        groups.sort(key=lambda row: -len(row[1]))
        assert groups[0][0] == (3, 3, 3) and groups[0][3] == s.lower[1, 0]
    for keep, modes, free, rate in groups:
        h = modes[0][0]
        rest = list(keep)
        rest.remove(h)
        cycles = []
        pos = 0
        for size in (h, *rest):
            cycles.append(list(range(pos, pos+size)))
            pos += size
        if s.key[:2] == (10, 3) and keep == (3, 3):
            assert free == 4 and rate == s.lower[4, 1]
            base = min(g for (j, k), g in s.lower.items() if j in (1, 2, 4) and (j, k) != (4, 1))
            p = wave(X[6:], 4, 1)
            F = combine((1, s.cost(X, cycles, base)), (rate-base, her(p, p)))
        else:
            F = s.cost(X, cycles, rate)
        tail = tuple(rest)+(1,)*free
        part = keep+(1,)*free
        prefix = "-".join(map(str, s.key))+":"+"+".join(map(str, part))
        rows = list(tests(s, X, cycles, modes, tail))
        assert rows
        for name, forms in rows:
            yield prefix+":"+name, X, s.Z, [F, *forms]


def cases(nine=False, *, block=None):
    if block is not None:
        assert not nine and block in TEN
        if block == "third10":
            leaves, depth = phase_cover()
            print("PASS phase/radius cover:", leaves, "triangle pairs, depth", depth)
        for left, right, a, c in intervals(10, 15):
            d, e = sorted((a, c))
            if block == "long10" and d > 5:
                yield from long_rings(Cell(list(range(e, 11)), left, right, a, c, None))
            if (block == "short10" and d in (2, 4, 5)) or (block == "third10" and d == 3):
                yield from winners(Cell([10], left, right, 10//a*a, 10//c*c, None))
        return
    for s in cells(nine):
        yield from winners(s)


def check(X, Z, forms, data):
    assert 2 <= len(forms) <= {9: 46, 10: 69}.get(len(X), 24) and type(data) is list
    if len(data) == 2:
        assert all(type(k) is int and 0 <= k <= b.LIMIT for k in data)
        positive(combine((Q(data[0], b.SCALE), forms[0]), (Q(data[1], b.SCALE), forms[1])))
        return 1
    return b.check(X, Z, forms, data)


def replay(records, nine=False, *, block=None):
    seen = set()
    parts = defaultdict(set)
    rows, pencils = Counter(), Counter()
    total = 0
    for (name, X, Z, forms), record in zip(cases(nine, block=block), records, strict=True):
        assert type(record) is list and len(record) == 2 and record[0] == name and name not in seen, name
        seen.add(name)
        sector, part, _ = name.split(":")
        parts[sector].add(part)
        rows[sector] += 1
        count = check(X, Z, forms, record[1])
        pencils[sector] += count == 1
        total += count
    unit_name = "partitions," if not block else ("rings," if block == "long10" else "templates,")
    for sector in rows:
        print(sector, len(parts[sector]), unit_name, rows[sector], "rows,", pencils[sector], "pencils")
    label = "9: 13 incidences," if nine else "6-8: 23 incidences,"
    if block == "long10":
        assert len(rows) == 6
        label = "10 (d>5): 6 incidences,"
    if block == "short10":
        assert len(rows) == 7
        label = "10 (d=2,4,5): 7 incidences,"
    if block == "third10":
        assert len(rows) == 2
        label = "10 (d=3): 2 incidences,"
    print("PASS", label, len(rows), "groups,", sum(map(len, parts.values())),
          "winning", unit_name, len(seen), "rows,", sum(pencils.values()), "pencils,", total, "strict checks")
    return set(rows), len(seen), total


def options(parser):
    subset = parser.add_mutually_exclusive_group()
    subset.add_argument("--nine", action="store_true", help="order nine instead of 6-8")
    subset.add_argument("--block", choices=TEN, help="another sector block instead of 6-8")
    return subset


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    options(parser).add_argument("--ten", action="store_true", help="all three blocks at ten")
    args = parser.parse_args()
    covered = set()
    rows = checks = 0
    for block in (TEN if args.ten else (args.block,)):
        packet = block or ("unified9" if args.nine else "unified")
        keys, n, count = replay(json.loads((HERE / (packet+".json")).read_bytes()), args.nine, block=block)
        assert covered.isdisjoint(keys)
        covered.update(keys)
        rows += n
        checks += count
    if args.ten:
        assert covered == {f"10-{min(a,c)}-{max(a,c)}" for _, _, a, c in intervals(10, 15)}
        print("PASS 10: 15/15 noninitial sectors,", rows, "rows,", checks, "strict checks")
