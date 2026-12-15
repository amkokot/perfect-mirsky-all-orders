"""One exact assignment price per winning wave. See JOINT.txt."""
import argparse
from collections import Counter
import json
from math import gcd
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import farey
import unified as u
from rings import Sector
from verify import ERR, Q, add, conj, cos, mul, positive, real, scale, unit


# Winning length : permitted lengths of ALL remaining cycles.
EARLY = {
    (6, 3, 4): {3: (1, 2), 5: (1,)},
    (6, 3, 5): {3: (1, 2)},
    (7, 2, 7): {5: (1,)},
    (7, 3, 5): {3: (1, 2)},
    (7, 4, 5): {6: (1,)},
    (7, 4, 7): {5: (1, 2), 6: (1,)},
    (8, 2, 7): {5: (1, 3)},
    (8, 3, 7): {3: (1, 2), 6: (1,)},
    (8, 3, 8): {3: (1, 2), 6: (1, 2)},
    (8, 4, 5): {6: (2,)},
    (8, 5, 6): {5: (1, 2, 3), 7: (1,)},
    (9, 2, 9): {5: (1, 3)},
    (9, 3, 7): {4: (1, 2, 5)},
    (9, 5, 6): {5: (1, 2, 3), 7: (2,), 8: (1,)},
    (9, 5, 8): {7: (1,), 9: ()},
    (9, 5, 9): {5: (2,), 6: (1, 2, 3), 7: (1, 2), 8: (1,)},
    (10, 2, 9): {7: (1, 3)},
    (10, 3, 8): {3: (1, 2, 4, 7), 6: (1, 2, 4), 9: (1,)},
    (10, 4, 7): {4: (1, 2, 6)},
    (10, 6, 7): {6: (1, 2, 3, 4), 9: (1,)},
}

# Sector uses percent on the RIGHT endpoint. Prefixes refer to the
# indicated packet only. Never drop the relaxed costs used by merges.
LATE = {
    (11, 3, 10): (30, "thirds10", {
        3: ((1, 2, 4, 5), ("single-3-", "weak-5-")), 9: ((1, 2), ("single-9-",))}),
    (11, 3, 11): (72, "thirds11", {
        3: ((1, 2, 4, 5, 7), ("single-3-", "weak-5-", "weak-7-")), 9: ((1, 2), ("single-9-",))}),
    (11, 4, 9): (42, "fourths9", {4: ((1, 2, 3, 6), ("single-4-",))}),
    (11, 4, 11): (80, "fourths11", {
        4: ((1, 2, 3, 6), ("single-4-",)), 9: ((1, 2), ("ring-9-",))}),
    (11, 5, 7): (40, "relay", {
        5: ((1, 2, 3, 4, 6), ("single-",)), 8: ((1, 2, 3), ("direct-8",)), 9: ((1, 2), ("direct-9",))}),
    (11, 6, 7): (56, "sixths7", {
        6: ((1, 2, 3, 4), ("ring-6-",)), 10: ((1,), ("ring-10-",))}),
    (11, 6, 11): (78, "sixths11", {
        6: ((1, 2, 3, 4), ("ring-6-",)), 7: ((1, 2, 3, 4), ("seven",))}),
    (12, 5, 8): (68, "rings8", {5: ((1, 2, 4, 7), ("five-0-", "five-7-"))}),
    (13, 5, 9): (53, "thirteen", {5: ((1, 2, 3, 7), ("five-0-", "five-7-"))}),
}

SCALE = 10**10
ZERO = real(Q(0))


def sector(key, rays):
    n, d, e = key
    x, y = rays[key]
    a, b = x.denominator, y.denominator
    assert sorted((a, b)) == [d, e] and n < a+b and y-x == Q(1, a*b)
    if key in EARLY:
        return u.Cell([n], x, y, n//a*a, n//b*b, n if farey.clip(*key) else None)
    return Sector(x, y, Q(LATE[key][0], 100), order=n)


def lower(s, h, k):
    t = Q(2*k, h)
    return s.height-s.t*cos(t-s.L)-(1-s.t)*cos(t-s.R)-2*ERR


class Wave:
    def __init__(self, s, rays, h, tail):
        x, y = rays
        n = s.order
        self.h = h
        self.m = m = n-h
        assert 3 <= h <= n <= 13 and bool(tail) == bool(m)
        assert all(1 <= j <= m for j in tail)
        k, = (i for i in range(h) if lower(s, h, i) < -4*ERR)
        self.k = k
        self.r = r = gcd(k, h)
        self.period = q = h//r
        b = n//q*q
        assert q >= 3
        psi = Q(2*int(b*x)+1, b)
        assert 2*y <= psi+Q(1, b)
        self.eta, self.c = unit(-psi), cos(Q(1, b))
        self.double = q == b
        if self.double:
            assert q == h
            self.p = int(h*x)
            self.ties = (self.p, self.p+1)
            self.modes = list(range(1, h))
            G = [lower(s, h, k*i % h) for i in self.modes]
        else:
            assert u.distance(Q(2*k, h)-psi) == Q(1, b)
            self.p = 1
            self.ties = (1,)
            self.modes = [k]+[i for i in range(1, h) if i != k]
            G = [lower(s, h, i) for i in self.modes]
        self.extra = None
        if m:
            self.modes.append(0)
            g0 = lower(s, 1, 0)
            H = []
            for j in tail:
                fees = [lower(s, j, l) for l in range(j)]
                assert fees[0] == g0 and min(fees) > 0
                H.append(sum(1/f for f in fees)/j)
            G.append(g0*n/m)
            if m > 1:
                radius = h*(max(H)-1/(m*g0))
                assert radius > 0
                self.extra = 1/radius
        assert G[0] < 0 < min(G[1:])
        self.G = G
        self.Z = s.Z
        self.fixed = b in (n//x.denominator*x.denominator, n//y.denominator*y.denominator)
        assert r == 1 or self.fixed
        self.kernel = set()
        if self.fixed:
            self.kernel.add(0)
            for a, i in enumerate(self.modes):
                if self.double:
                    if any(Q(i*j % h, h) in (x, y) for j in self.ties):
                        self.kernel.add(a)
                elif i % r:
                    self.kernel.add(a)
        self.live = [a for a in range(len(G)) if a not in self.kernel]
        assert self.live

    def free(self, step, a, b):
        if not step or self.double:
            return a in self.live and b in self.live
        return (self.modes[b]-self.modes[a]) % self.r == 0


def check(wave, data):
    assert type(data) is list and all(type(v) is int and abs(v) <= 10000*SCALE for v in data)
    it = iter(data)

    def take():
        return Q(next(it), SCALE)

    h, m, p = wave.h, wave.m, wave.p
    modes, G, live = wave.modes, wave.G, wave.live
    v = len(modes)
    W, T = [ZERO]*v, [Q(0)]*v
    if wave.fixed:
        W[0], T[0] = wave.eta, wave.c
    for a in live:
        W[a] = take(), take()
        T[a] = take()
    counts = Counter(waves=1, fixed=int(wave.fixed), repeated=int(wave.r > 1))
    for z in wave.Z:
        R = [mul(w, z)[0]-t for w, t in zip(W, T)]
        if not wave.fixed:
            assert R[0] > Q("1e-10")
            counts["scalar"] += 1
        for a in live:
            if a:
                assert G[a]*R[0]-G[0]*R[a] > Q("1e-10")
                counts["scalar"] += 1

    roots = [unit(Q(2*j, h)) for j in range(h)]

    def root(j):
        return roots[j % h]

    def score(a, b, j):
        return scale(add(mul(W[a], root(j*modes[b])),
                         conj(mul(W[b], root(j*modes[a])))), Q(1, 2))

    # Two consecutive combined prices determine the complete cyclic family.
    U, V = {}, {}
    for step, table in enumerate((U, V)):
        for a in range(v):
            for b in range(a+1, v):
                if wave.free(step, a, b):
                    table[a, b] = take(), take()
                elif step and not wave.double:
                    table[a, b] = mul(U[a, b], root(modes[b]-modes[a]))
                else:
                    table[a, b] = score(a, b, p+step)

    def matrix(j, outside):
        anchor = wave.fixed and not outside and j in wave.ties
        if anchor:
            counts["kernel"] += 1
            weight = Q(0)
        else:
            weight = take()
            assert weight >= 0
        rates = G+[wave.extra] if outside and wave.extra is not None else G
        size = len(rates)
        A = [[ZERO]*size for _ in range(size)]
        for a in range(v):
            A[a][a] = real(T[a])
            for b in range(a+1, v):
                z = ZERO
                for l in range((j-p) % h):
                    z = add(z, root(l*(modes[b]-modes[a])))
                A[a][b] = add(U[a, b], mul(z, add(V[a, b], scale(U[a, b], -1))))
        if outside:
            X = [real(Q(-h, m) if i == 0 else Q(0)) for i in modes]
            if size > v:
                X.append(real(Q(1)))
        else:
            X = [root(j*i) for i in modes]
        B = W+[ZERO]*(size-v)
        for a in range(size):
            A[a][a] = add(A[a][a], real(weight*rates[a]))
            for b in range(a, size):
                cost = add(mul(B[a], X[b]), conj(mul(B[b], X[a])))
                A[a][b] = add(A[a][b], scale(cost, Q(-1, 2)))
                A[b][a] = conj(A[a][b])
        if anchor:
            # The omitted rows vanish algebraically, not by a small-pivot rule.
            A = [[A[a][b] for b in live] for a in live]
        positive(A)
        counts["matrices"] += 1

    # The other shifts are unitarily conjugate, even for outside arrivals.
    for j in range(wave.period):
        matrix(j, False)
        if m:
            matrix(j, True)
    assert next(it, None) is None
    return counts


def rules(key):
    if key in EARLY:
        return EARLY[key]
    return {h: row[0] for h, row in LATE[key][2].items()}


def sources(key, s, wave, tail):
    n, d, e = key
    h = wave.h
    if key in LATE:
        return LATE[key][2][h][1]
    prefix = f"{n}-{d}-{e}:"
    if n == 10 and d > 5:
        assert 2*h > n and tail == tuple(range(1, n-h+1))
        return (prefix+f"{h}:",)
    labels = []
    for keep, modes, free, rate in u.templates(s):
        if modes != [(h, wave.k)]:
            continue
        rest = list(keep)
        rest.remove(h)
        # Every freed part must pay at least the pooled rate.
        rest.extend(j for j in range(1, free+1)
                    if min(s.lower[j, i] for i in range(j)) >= rate)
        if set(rest) <= set(tail):
            labels.append(prefix+"+".join(map(str, keep+(1,)*free))+":")
    assert labels, (key, h)
    return tuple(labels)


def replay(rays, keys):
    records = json.loads((HERE / "joint.json").read_bytes())
    assert type(records) is list
    expected = [(key, h, tail) for key in sorted(EARLY | LATE) for h, tail in rules(key).items()]
    counts, covered = Counter(), {}
    for (key, h, tail), record in zip(expected, records, strict=True):
        assert type(record) is list and len(record) == 2
        name, data = record
        assert name == "-".join(map(str, (*key, h)))
        if key in keys:
            s = sector(key, rays)
            w = Wave(s, rays[key], h, tail)
            counts.update(check(w, data))
            labels = sources(key, s, w, tail)
            prior = covered.get(key, ())
            assert all(not tag.startswith(prior) for tag in labels)
            covered[key] = prior + labels
    return counts, covered


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    from paper import route
    rays, keys, _, _ = route(26)
    assert (EARLY | LATE).keys() <= keys.keys()
    counts, covered = replay(rays, keys)
    assert len(covered) == 29 and sum(len(covered[k]) for k in EARLY) == 59
    print("PASS joint prices:", dict(counts))
