"""Check the polygon boundary and return its constant-sector windows, not PM."""
from collections import defaultdict
from functools import cache
from math import gcd
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

sys.path.insert(0, str(Path(__file__).resolve().parent))
from composition import pairs
from verify import ERR, Q, cos


def clip(n, d, e):
    return (e == d+1 and n == 2*d-1) or (n, d, e) == (7, 3, 5)


def changes(n, d, e):
    return d+e == n+1 or (n+1) % d == 0 or clip(n+1, d, e)


@cache
def excess(m, turn):
    u = (m*turn) % 1
    if not u:
        return Q(0), Q(0)
    a, b = cos((1-2*u)/m), cos(Q(1, m))
    assert a-ERR > b+ERR > 2*ERR
    return (a-ERR)/(b+ERR)-1, (a+ERR)/(b-ERR)-1


def boundary(n, d, e):
    left = Q(-pow(e, -1, d) % d, d)
    right = left+Q(1, d*e)
    assert left.denominator == d and right.denominator == e and 0 < left < right < 1
    M = n//d*d
    x, y = excess(e, left), excess(M, right)
    assert x[0] > 0 and y[0] > 0
    extra = []
    for m in range(3, n+1):
        if m in (M, e):
            continue
        assert m*right <= int(m*left)+1
        a, b = excess(m, left), excess(m, right)
        if a[0]/x[1]+b[0]/y[1] > 1:
            continue
        assert a[1]/x[0]+b[1]/y[0] < 1, ("unresolved crossing", n, d, e, m)
        extra.append(m)
    assert extra == ([n] if clip(n, d, e) else []), (n, d, e, extra)
    return M, tuple(extra)


def windows(last):
    """Assign each incidence at 6..last to the last identical boundary."""
    assert 6 <= last <= 32
    groups = defaultdict(list)
    previous = {}
    for n in range(4, last+1):
        current = {(d, e): boundary(n, d, e) for d, e in pairs(n)}
        if previous:
            moved = {p for p in previous if previous[p] != current.get(p)}
            assert moved == {p for p in previous if changes(n-1, *p)}
            phi = sum(gcd(j, n) == 1 for j in range(1, n))
            assert len(moved) == n-2-phi//2+(n % 2)+(n == 7)
        if n >= 6:
            for (d, e), shape in current.items():
                groups[d, e, shape].append(n)
        previous = current

    result = {}
    for (d, e, _), orders in groups.items():
        N = orders[-1]
        assert orders == list(range(orders[0], N+1))
        assert N == last or changes(N, d, e)
        assert (N, d, e) not in result
        result[N, d, e] = tuple(orders)
    return result


if __name__ == "__main__":
    if sys.argv[1:]:
        raise SystemExit("Usage: farey.py")
    groups = windows(32)
    below = [ns for (n, _, _), ns in groups.items() if n < 32]
    tail = [ns[:-1] for (n, _, _), ns in groups.items() if n == 32 and len(ns) > 1]
    assert (len(below), sum(map(len, below))) == (313, 1032)
    assert (len(tail), sum(map(len, tail))) == (131, 593)
    print("PASS polygon boundaries 4..32; 6..31: 313 changes cover 1032 incidences,",
          "131 sectors at 32 receive the remaining 593 (geometry only)")
