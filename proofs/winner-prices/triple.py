"""Three profitable triangles at eleven. Replay after thirds.py."""
from itertools import permutations, product
import json
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import balance as b
from balance import Q, combine, cos, her, linear, times, unit
from rings import directed, projected, wave
from thirds import doubled, geometry, ledger
from verify import ERR


PATTERNS = ((0,), (0, 0), (0, 3), (0, 0, 0), (0, 3, 3), (0, 2, 4))
WEIGHTS = tuple(Q(i, 1000) for i in (500, 740, 799, 820, 915, 912))


def orbit(pattern):
    # Phase indices in pi/9, modulo a common phase. -1 means inactive.
    m = len(pattern)
    seen = set()
    for locations in permutations(range(3), m):
        for twists in product((0, 6, 12), repeat=m-1):
            row = [-1]*3
            for j, a, t in zip(locations, pattern, (0, *twists), strict=True):
                row[j] = a+t
            offset = row[min(locations)]
            seen.add(tuple((v-offset) % 18 if v >= 0 else -1 for v in row))
    return sorted(seen)


ORBITS = [orbit(pattern) for pattern in PATTERNS]
assert tuple(map(len, ORBITS)) == (3, 9, 9, 9, 27, 18)


def cover():
    # For z=(1,x+iy,u+iv), support the positive square at the box center.
    scale = 10**10
    phases = [tuple(round(t*scale) for t in unit(Q(-j, 9))) for j in range(18)]
    phases.append((0, 0))
    tests = []
    for t, family in enumerate(ORBITS):
        cost = WEIGHTS[t]*len(PATTERNS[t])*scale**2
        assert cost.denominator == 1
        for a, p, q in family:
            tests.append((*phases[a], *phases[p], *phases[q], int(cost)))

    steps = tuple(product((-1, 1), repeat=4))
    stack = [(2, 1, y, 1, v) for y, v in product((-1, 1), repeat=2)]
    leaves = deepest = 0
    while stack:
        d, x, y, u, v = stack.pop()
        mass = d*d+x*x+y*y+u*u+v*v
        for a, b0, c, e, f, g, cost in tests:
            r = d*a+c*x-e*y+f*u-g*v
            s = d*b0+e*x+c*y+g*u+f*v
            value = r*r+s*s-cost*(mass+4)
            if value <= 0:
                continue
            slope = (abs(r*c+s*e-cost*x)+abs(s*c-r*e-cost*y)
                     + abs(r*f+s*g-cost*u)+abs(s*f-r*g-cost*v))
            if value-2*slope > 10**13*d*d:
                leaves += 1
                deepest = max(deepest, d)
                break
        else:
            assert d < 1024, ("uncovered coefficient box", d, x, y, u, v)
            stack.extend((2*d, 2*x+i, 2*y+j, 2*u+k, 2*v+l) for i, j, k, l in steps)
    return leaves, deepest


def energy(waves, row):
    terms = [(1, times(unit(Q(-a, 9)), w)) for w, a in zip(waves, row, strict=True) if a >= 0]
    v = linear(*terms)
    return combine((Q(1, len(terms)), her(v, v)))


def comparisons(X, k):
    waves = [wave(X[j:], 3, 1) for j in (0, 3, 6)]
    mass = combine(*[(1, her(w, w)) for w in waves])
    pattern = PATTERNS[k]
    row = pattern+(-1,)*(3-len(pattern))
    assert row in ORBITS[k]
    E = energy(waves, row)
    yield combine((WEIGHTS[k], mass), (-1, E))
    for t, family in enumerate(ORBITS):
        for other in family:
            if other == row:
                continue
            # Omit distant competitors. Every retained comparison follows
            # from maximality, regardless of the filter's precision.
            diff = [a-b for a, b in zip(row, other) if min(a, b) >= 0]
            size = sum(cos(Q(a-b, 9)) for a in diff for b in diff)
            if size >= Q(".54")**2*len(pattern)*len(PATTERNS[t]):
                yield combine((1/WEIGHTS[t], energy(waves, other)), (-1/WEIGHTS[k], E))


def defects(X, k, psi):
    assert len(X) in (9, 10, 11) and psi in (Q(5, 9), Q(7, 9))
    tail = [9] if len(X) > 9 else []
    if k in (0, 1, 3):
        h = 3*len(PATTERNS[k])
        yield from projected(X, h, 1, psi, [h, *tail] if h < 9 else tail, period=3)
    elif k == 2:
        Y = [X[j] for i in range(3) for j in (i, i+3)]+X[6:]
        s = 1 if psi == Q(5, 9) else 3
        yield from directed(Y, 6, psi, 2, s, [0], [6, *tail], frequency=1, support=9)
    elif k == 4:
        yield from doubled(X, psi, 1)
    else:
        assert k == 5
        Y = [X[j] for i in range(3) for j in (i, i+3, i+6)]+X[9:]
        s = 2 if psi == Q(5, 9) else 4
        yield from directed(Y, 9, psi, 3, s, [0], tail, frequency=1)


def cases(other):
    sector, psi = geometry(other)
    ledger(sector, other)
    X = b.marks(11)
    F = sector.cost(X, [[0, 1, 2], [3, 4, 5], [6, 7, 8], [9, 10]], 0)
    rates = sector.rates({(3, 1), (6, 2), (9, 3), (11, 4)} | ({(10, 3)} if other == 10 else set()))
    # Compare a lower rate with an upper rate, not two lower rates.
    assert rates[2][0] > rates[2][1]+4*ERR+Q(".9")
    for k, rows in enumerate((8, 8, 16, 5, 21, 16)):
        tests = list(comparisons(X, k))
        assert len(tests) <= 75
        edges = list(defects(X, k, psi))
        assert len(edges) == rows
        for name, H in edges:
            yield f"{k}-{name}", X, sector.Z, [F, H, *tests]


if __name__ == "__main__":
    leaves, deepest = cover()
    print("PASS coefficient cover:", leaves, "leaves, minimum half-width 1/"+str(deepest))
    for other in (10, 11):
        table = json.loads((HERE / f"triple{other}.json").read_bytes())
        total = 0
        for name, X, Z, forms in cases(other):
            total += b.check(X, Z, forms, table.pop(name))
        assert not table and total == 74*124
        print(f"PASS three triangles: (3,{other}) at 11, 74 rows, {total} strict checks")
