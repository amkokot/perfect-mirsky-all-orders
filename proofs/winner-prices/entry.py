"""Compile the first-entry cells and positive-contact tests of ENTRY.txt, not PM."""
from collections import Counter
from dataclasses import dataclass
from itertools import pairwise
from math import ceil, floor
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

sys.path.insert(0, str(Path(__file__).resolve().parent))
from composition import ceiling, pairs
from farey import changes, clip, excess, windows
from verify import ERR, Q, cos


@dataclass(frozen=True)
class Bound:
    lo: Q
    hi: Q

    def __add__(self, b):
        return Bound(self.lo+b.lo, self.hi+b.hi)

    def __sub__(self, b):
        return Bound(self.lo-b.hi, self.hi-b.lo)

    def __mul__(self, b):
        assert self.lo >= 0 and b.lo >= 0
        return Bound(self.lo*b.lo, self.hi*b.hi)

    def __truediv__(self, b):
        assert self.lo >= 0 and b.lo > 0
        return Bound(self.lo/b.hi, self.hi/b.lo)

    def grid(self, scale):
        a, b = floor(self.lo*scale), ceil(self.hi*scale)
        assert 0 <= b-a <= 2
        return a, b


ZERO, ONE = (Bound(Q(i), Q(i)) for i in (0, 1))


def cosine(t):
    x = cos(t)
    return Bound(x-ERR, x+ERR)


def cell(n, d, e):
    """Chains in (t,s), always oriented from denominator d to denominator e."""
    m, M = n+1, n//d*d
    x = Q(-pow(e, -1, d) % d, d)
    y = x+Q(1, d*e)
    A, B = Bound(*excess(e, x)), Bound(*excess(M, y))
    assert min(A.lo, B.lo) > 0

    def ends(l, r):
        return (l, B*l), (r, A*(ONE-r))

    def corners(j):
        u, v = Bound(*excess(j, x)), Bound(*excess(j, y))
        assert min(u.lo, v.lo) > 0 and (u/A+v/B).hi < 1
        return ends(u/(u+B-v), (A-u)/(A-u+v))

    c = A/(A+B)
    peak = c, B*c
    extra = clip(n, d, e)
    bends = corners(n) if extra else (peak,)
    old = ((ZERO, ZERO), *bends, (ONE, ZERO))
    if d+e == m:
        kind = "S"
        p, q = Bound(*excess(m, x)), Bound(*excess(m, y))
        a = ONE-cosine(Q(d+2, d*m))/cosine(Q(1, m))
        b = ONE-cosine(Q(e+2, e*m))/cosine(Q(1, m))
        assert 0 < p.lo <= p.hi < min(A.lo, a.lo)
        assert 0 < q.lo <= q.hi < min(B.lo, b.lo)
        if extra:
            assert p.hi < excess(n, x)[0] and q.hi < excess(n, y)[0]
        left, right = ends(p/(p+B+b), (A+a)/(A+a+q))
        outer = (left, (p/(p+b), ZERO), (a/(a+q), ZERO), right)
    elif m % d == 0:
        kind = "M"
        b = Bound(*excess(m, y))
        assert 0 < b.lo <= b.hi < B.lo
        if extra:
            assert (Bound(*excess(n, x))/A+Bound(*excess(n, y))/b).lo > 1
        outer = ends(ZERO, A/(A+b))
    else:
        kind = "C"
        assert not extra and clip(m, d, e)
        outer = corners(m)
    inside = (outer[0], *bends, outer[-1])
    for chain in (old, outer, inside):
        assert all(t.hi < u.lo for (t, _), (u, _) in pairwise(chain))
    assert outer[0][0].hi < c.lo and c.hi < outer[-1][0].lo

    through_one = M == d and e == d+1
    assert through_one == (int(M*(x+y)/2) in (0, M-1))
    assert int(e*(x+y)/2) not in (0, e-1)
    if extra:
        assert int(n*(x+y)/2) not in (0, n-1)
    retained = inside[int(through_one):]
    zero = (inside[0], peak, inside[-1])[int(through_one):] if extra else ()
    return kind, old, outer, inside, retained, zero


def area(sine, outer, inside):
    # Twice the physical area, not the area in the (t,s) diagram.
    def chain(points):
        return sum(((u-t)/((ONE+s)*(ONE+v)) for (t, s), (u, v) in pairwise(points)), ZERO)

    result = sine*(chain(outer)-chain(inside))
    assert result.lo > 0
    return result


def show(points):
    def field(x):
        a, b = x.grid(10**12)
        return f"{a}:{b}"

    return " ".join(f"{field(t)},{field(s)}" for t, s in points)


def audit(list_cells):
    groups = windows(26)
    events = {k for k in groups if k[0] < 26}
    assert events == {(n, d, e) for n in range(6, 26) for d, e in pairs(n) if changes(n, d, e)}
    census, shapes, marked = Counter(), Counter(), Counter()
    totals = {tag: [ZERO]*4 for tag in ("S", "M", "C", "all")}
    if list_cells:
        print("n d e event   contact tLo:tHi,sLo:sHi in 10^-12; Z = zero-label alternative")
    for n, d, e in sorted(events):
        kind, old, outer, inside, retained, zero = cell(n, d, e)
        census[kind, len(outer)+len(inside)-2] += 1
        shapes[len(retained)] += 1
        if kind != "C":
            marked[kind] += 1
        else:
            assert ceiling(n, d, e) == n+1
            assert (n+1, d, e) in events
        if zero:
            assert (n-1, d, e) in events and clip(n, d, e)
            before = cell(n-1, d, e)[4]
            if kind == "M":
                assert before == (zero[0], retained[1]) and zero[1] == retained[2]
            else:
                assert kind == "S" and retained[1:3] == (before[0], before[2])
                assert zero == (retained[0], before[1], retained[-1])
            marked["Z", len(zero)] += 1
        if list_cells:
            print(n, d, e, kind, show(retained))
            if zero:
                print(n, d, e, "Z", show(zero))

        sine = cosine(Q(1, 2)-Q(2, d*e))
        full = area(sine, (old[0], old[-1]), old)
        first = area(sine, outer, inside)
        hull = ZERO if len(retained) == 2 else area(sine, (retained[0], retained[-1]), retained)
        width = retained[-1][0]-retained[0][0]
        assert hull == first or hull.hi < first.lo
        assert first.hi < full.lo and 0 < width.lo <= width.hi < 1
        for tag in (kind, "all"):
            for i, value in enumerate((full, first, hull, width)):
                lo, hi = value.grid(10**17)
                totals[tag][i] += Bound(Q(lo, 10**17), Q(hi, 10**17))

    assert census == {("S", 5): 79, ("S", 6): 1, ("M", 3): 100, ("M", 4): 10, ("C", 3): 11}
    assert shapes == {2: 10, 3: 190, 4: 1}
    assert marked == {"S": 80, "M": 110, ("Z", 2): 10, ("Z", 3): 1}
    assert not any(clip(*k) for k in groups if k[0] == 26)
    print("PASS geometry only: 201 first entries; 10 segments, 190 triangles, 1 quadrilateral")
    print("80 S + 110 M marked groups; 11 zero alternatives; no clip at 26")
    print("Parts per million (outward): area first/full, area hull/full, mean retained t width")
    for tag, (full, first, hull, width) in totals.items():
        k = Q(sum(v for (j, _), v in census.items() if tag in (j, "all")))
        print(tag, *(v.grid(10**6) for v in (first/full, hull/full, width/Bound(k, k))))


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--cells"]):
        raise SystemExit("Usage: entry.py [--cells]")
    audit(bool(sys.argv[1:]))
