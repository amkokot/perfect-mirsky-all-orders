"""Directed ring prices: exact replay of (5,9) at order twelve."""
from collections import Counter
import json
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import balance as b
from balance import combine, her, linear, times
from verify import Q, ERR, add, cos, partitions, scale, unit


def crossing(L, l, R, r, minimum):
    x, y = unit(L)
    v, w = unit(R)
    c, D = cos(l), cos(r)
    det = x*w-y*v
    assert det > max(minimum, Q(1, 4))
    return (w*c-y*D)/det, (x*D-v*c)/det


class Sector:
    def __init__(self, left, right, t, *, order=12):
        a, d = left.as_integer_ratio()
        f, e = right.as_integer_ratio()
        assert 0 < left < right < Q(1, 2) and d*f-e*a == 1
        assert order in (9, 10, 11, 12, 13) and max(d, e) <= order < d+e and 0 < t < 1
        self.order = order
        self.t = t
        l, r = Q(1, order//e*e), Q(1, order//d*d)
        self.select(2*right-l, l, 2*left+r, r)
        bound = Q(".42") if order == 11 else Q(".49")
        if order == 10 and (left, right) == (Q(1, 3), Q(3, 8)):
            bound = Q(".46")  # sin(11 pi/72), CUBIC-10
        if order == 9 and (left, right) == (Q(2, 7), Q(1, 3)):
            bound = Q(".47")  # sin(10 pi/63), CUBIC-9
        self.Z = [unit(2*left), crossing(self.L, l, self.R, r, bound), unit(2*right)]

    def select(self, L, l, R, r):
        self.L, self.l, self.R, self.r = L, l, R, r
        self.height = self.t*cos(l)+(1-self.t)*cos(r)
        self.u = add(scale(unit(-L), self.t), scale(unit(-R), 1-self.t))

    def rates(self, negative):
        rates = {}
        for h in range(1, self.order+1):
            rates[h] = []
            for k in range(h):
                v = self.height-self.t*cos(Q(2*k, h)-self.L)-(1-self.t)*cos(Q(2*k, h)-self.R)
                if (h, k) in negative:
                    assert v+2*ERR < 0
                else:
                    assert v-2*ERR > 0
                rates[h].append(v-2*ERR)
        return rates

    def cost(self, X, cycles, rate):
        # Only the named cycles retain their actual successor terms.
        m = sum(map(len, cycles))
        assert len(X) == self.order and 0 <= rate <= 2
        assert sorted(i for cycle in cycles for i in cycle) == list(range(m))
        return combine(*[(self.height, her(x, x)) for x in X[:m]],
                       *[(-1, her(X[i], times(self.u, X[j]))) for cycle in cycles
                         for i, j in zip(cycle, cycle[1:]+cycle[:1])],
                       *[(rate, her(x, x)) for x in X[m:]])


def wave(X, h, k):
    return linear(*[(b.invroot(h), times(unit(Q(-2*i*k, h)), X[i])) for i in range(h)])


def cap(w, p, r):
    assert 0 <= r <= 3
    return combine((1, her(p, p)), (-r**2, her(w, w)))


def projected(X, h, a, psi, arrivals, *, period=5):
    assert period in (2, 3, 4, 5) and h % period == 0 and period <= h <= len(X)
    assert Q(a, period).denominator == period
    w = wave(X, h, a*h//period)

    def score(i, j):
        return her(w, times(unit(-psi-Q(2*a*i, period)), X[j]))

    for j in range(period):
        if j != 1:
            yield f"wrong-{j}", combine((1, score(j-1, j)), (-1, score(0, j)))
    for k in arrivals:
        for j in range(period):
            yield f"out-{k}-{j}", combine((1, score(j-1, j)), (-1, score(0, k)))


def directed(X, h, psi, r, s, rows, arrivals, *, frequency=None, support=None):
    # X is in the order used for the two shifts, not necessarily winner order.
    m = h if support is None else support
    assert (psi*m).denominator == 1 and int(psi*m) % 2 == 1
    if frequency is None:
        assert m == h
        W = X[:h]
        H = combine(*[(cos(Q(1, h)), her(x, x)) for x in W])
    else:
        w = wave(X, h, frequency)
        W = [times(scale(unit(Q(2*i*frequency, h)), b.invroot(h)), w) for i in range(h)]
        H = combine((cos(Q(1, m)), her(w, w)))
        for k in (r, s):
            arc = (Q(2*k*frequency, h)-psi) % 2
            if m == h:
                assert min(arc, 2-arc) == Q(1, m)
            else:
                assert (m, h) == (9, 6) and min(arc, 2-arc) >= Q(1, m)

    def score(i, j):
        return her(W[i], times(unit(-psi), X[j]))

    def target(k):
        S = [score(i, (i+k) % h) for i in range(h)]
        gap = combine((1, H), *[(-1, V) for V in S])
        return [combine((1, V), (Q(1, h), gap)) for V in S]

    T, U = target(r), target(s)
    B = {0: combine((0, H))}
    j = 0
    for _ in range(h-1):
        i = (j-r) % h
        k = (i+s) % h
        assert k not in B
        B[k] = combine((1, B[j]), (1, U[i]), (-1, T[i]))
        j = k
    for i in range(h):
        A = combine((1, T[i]), (-1, B[(i+r) % h]))
        assert combine((1, A), (1, B[(i+s) % h])) == U[i]
        if i not in rows:
            continue
        for j in range(h):
            if (j-i) % h not in (r, s):
                yield f"in-{i}-{j}", combine((1, A), (1, B[j]), (-1, score(i, j)))
        for k in arrivals:
            for j in range(h):
                yield f"out-{i}-{k}-{j}", combine((1, A), (1, B[j]), (-1, score(i, k)))


def aligned_merges(X, sector, A, B, rate):
    # Requires prior exclusion of the merged cycle at precisely this tail rate.
    assert len(A) == len(B)
    return [combine((-1, sector.cost(X, [A[k:]+A[:k]+B[k:]+B[:k]], rate)))
            for k in range(len(A))]


def double_five(X, sector, rate, a, psi, cap, split):
    A, B = list(range(5)), list(range(5, 10))
    F = sector.cost(X, [A, B], rate)
    merges = aligned_merges(X, sector, A, B, rate)
    w, p = wave(X, 5, a), wave(X[5:], 5, a)
    small = combine((1, her(p, p)), (-cap**2, her(w, w)))
    for name, E in projected(X, 5, a, psi, [5, 10]):
        yield "two-low-"+name, [F, E, small, *merges]

    order = combine((1, her(p, p)), (-1, her(w, w)))
    aligned = b.disk(w, p, cap, 1, 0, split)
    yield "aligned", [F, aligned, order, *merges]
    for side in (-1, 1):
        center, width = side*(Q(1, 5)+split)/2, (Q(1, 5)-split)/2
        R = b.disk(w, p, cap, 1, center, width)
        Y = X.copy()
        for i in range(5):
            Y[(2*a*i) % 10] = X[i]
            Y[(2*a*i+side) % 10] = X[i+5]
        r = 2*a
        s = int(10*psi)-r
        assert r+s == 10*psi and abs(r-s) == 1
        for name, E in directed(Y, 10, psi, r, s, [0, 1], [10]):
            yield f"lace-{side}-{name}", [F, E, R, order, *merges]


def ledger9(sector):
    rates = sector.rates({(5, 1), (9, 2), (10, 2)})
    counts = Counter()
    for part in partitions(12, 12):
        rest = list(part)
        if 9 in part or 10 in part:
            h = rest.pop(0)
            kind, rate = str(h), Q(".226" if h == 9 else ".746")
        elif 5 in part:
            rest.remove(5)
            if 5 in rest:
                rest.remove(5)
                kind, rate = "two", Q(".746")
            elif 4 in rest:
                rest.remove(4)
                kind, rate = "four", Q(".226")
            else:
                kind, rate = "single", Q(".01")
        else:
            continue
        for h in rest:
            assert min(rates[h]) > rate
            if kind == "single":
                assert h/sum(1/(v-rate) for v in rates[h]) >= Q(".085")
        counts[kind] += 1
    assert counts == {"9": 3, "10": 2, "single": 10, "four": 3, "two": 2}


def cases9():
    sector = Sector(Q(1, 5), Q(2, 9), Q(2, 5))
    ledger9(sector)
    X, Z = b.marks(12), sector.Z
    F = sector.cost(X, [list(range(9))], Q(".226"))
    for name, E in directed(X, 9, sector.L, 1, 5, [0], [9]):
        yield "nine-"+name, X, Z, [F, E]

    F = sector.cost(X, [list(range(10))], Q(".746"))
    for name, E in projected(X, 10, 1, sector.R, [10]):
        yield "ten-"+name, X, Z, [F, E]

    F = sector.cost(X, [list(range(5))], Q(".01"))
    paid = combine((1, F), (Q(".085"), her(X[5], X[5])))
    for name, E in projected(X, 5, 1, sector.R, [5]):
        yield "single-"+name, X, Z, [paid if name.startswith("out") else F, E]

    F = sector.cost(X, [list(range(5)), list(range(5, 9))], Q(".226"))
    w, p = wave(X, 5, 1), wave(X[5:], 4, 1)
    lo, hi = Q(".75"), Q("1.30")
    small = combine((1, her(p, p)), (-lo**2, her(w, w)))
    for name, E in projected(X, 5, 1, sector.R, [5, 9]):
        yield "four-low-"+name, X, Z, [F, E, small]
    yield "four-middle", X, Z, [F, b.disk(w, p, lo, hi, 0, Q(1, 20))]
    yield "four-high", X, Z, [F, combine((hi**2, her(w, w)), (-1, her(p, p)))]

    for name, forms in double_five(X, sector, Q(".746"), 1, sector.R, Q(".81"), Q(".07")):
        yield name, X, Z, forms


if __name__ == "__main__":
    table = json.loads((HERE / "rings9.json").read_bytes())
    total = 0
    for name, X, Z, forms in cases9():
        total += b.check(X, Z, forms, table.pop(name))
    assert not table and total == 137*147
    print("PASS (5,9) at 12: 20 winner partitions, 137 rows,", total, "strict checks")
