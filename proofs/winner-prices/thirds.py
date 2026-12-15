"""Third-root sectors at eleven: exact winning-mode and physical-price tests."""
from collections import Counter
import json
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import balance as b
from balance import Q, combine, cos, disk, her, linear, mul, times, unit
from rings import Sector, cap, directed, projected, wave
from verify import partitions


CHEAP, BASE, FIXED = Q(".08"), Q(".42"), Q("1.4")


def geometry(other):
    if other == 10:
        sector = Sector(Q(3, 10), Q(1, 3), Q(".30"), order=11)
        return sector, sector.L
    assert other == 11
    sector = Sector(Q(1, 3), Q(4, 11), Q(".72"), order=11)
    return sector, sector.R


def ledger(sector, other):
    modes = {(3, 1), (6, 2), (9, 3), (11, 4)}
    if other == 10:
        modes.add((10, 3))
        for z in sector.Z:
            assert mul(unit(Q(-7, 11)), z)[0]-cos(Q(1, 11)) > Q(".011")
    rates = sector.rates(modes)
    assert min(rates[1]) > FIXED and min(rates[2]) > BASE
    assert min(rates[4]) > CHEAP and min(rates[4][:1]+rates[4][2:]) > BASE
    counts = Counter()
    for part in partitions(11, 11):
        retained = tuple(h for h in part if h in (3, 6, 9, other, 11))
        if not retained:
            continue
        rest = [h for h in part if h not in retained]
        if retained in ((6,), (3, 3)):
            if rest == [5]:
                retained += (5,)
            else:
                assert rest == [4, 1] or max(rest) <= 2
        elif retained == (3,) and rest[0] > 4:
            retained += (rest.pop(0),)
            assert all(h <= 2 for h in rest)
        elif retained == (3,):
            assert all(min(rates[h]) > CHEAP for h in rest)
        else:
            assert all(h <= 2 for h in rest)
        counts[retained] += 1
    expected = {(11,): 1, (9,): 2, (6,): 4, (6, 5): 1, (3,): 9,
                (3, 5): 2, (3, 7): 1, (3, 8): 1, (3, 3): 4,
                (3, 3, 5): 1, (6, 3): 2, (3, 3, 3): 2}
    if other == 10:
        expected[(10,)] = 1
    assert counts == expected


def copies(X, h, psi, arrivals, offsets):
    # Put each possible active or missing column in the first copy in turn.
    for k in offsets:
        Y = X.copy()
        Y[:3], Y[k:k+3] = X[k:k+3], X[:3]
        for name, E in projected(Y, h, 1, psi, arrivals, period=3):
            yield f"{k}-{name}", E


def five_tail(X, sector, cycles, pentagon):
    if pentagon:
        return sector.cost(X, [*cycles, list(range(6, 11))], 0)
    q = wave(X[6:], 4, 1)
    return combine((1, sector.cost(X, cycles, BASE)), (CHEAP-BASE, her(q, q)))


def elementary(X, sector, psi, other):
    for h, k, s in ((11, 4, 9), (10, 3, 8)):
        if h < other:
            continue
        F = sector.cost(X, [list(range(h))], FIXED)
        arrivals = [10] if h == 10 else []
        for name, E in directed(X, h, Q(7, h), 1, s, [0], arrivals, frequency=k):
            yield f"ring-{h}-{name}", [F, E]
    for h, rate in ((9, BASE), (3, CHEAP)):
        F = sector.cost(X, [list(range(h))], rate)
        for name, E in projected(X, h, 1, psi, [h], period=3):
            yield f"single-{h}-{name}", [F, E]
    for pentagon in (False, True):
        F = five_tail(X, sector, [list(range(6))], pentagon)
        arrivals = [6] if pentagon else [6, 10]
        for name, E in projected(X, 6, 1, psi, arrivals, period=3):
            yield f"six-{int(pentagon)}-{name}", [F, E]
    for h in (5, 7, 8):
        F = sector.cost(X, [[0, 1, 2], list(range(3, 3+h))], BASE if h == 5 else FIXED)
        arrivals = [3, 3+h] if h < 8 else [3]
        if h != other-3:
            for name, E in projected(X, 3, 1, psi, arrivals, period=3):
                yield f"weak-{h}-{name}", [F, E]
            continue
        w, p = wave(X, 3, 1), wave(X[3:], h, h-5)
        cuts = [Q(k, 100) for k in (112, 140, 175, 220, 255)]
        small = cap(w, p, cuts[0])
        for name, E in projected(X, 3, 1, psi, arrivals, period=3):
            yield f"weak-{h}-low-{name}", [F, E, small]
        for l, r in zip(cuts, cuts[1:]):
            yield f"weak-{h}-mid-{int(100*l)}", [F, disk(w, p, l, r, 0, Q(1, 3*h))]
        yield f"weak-{h}-high", [F, combine((-1, cap(w, p, cuts[-1])))]


def two(X, sector, psi, pentagon):
    A, B = [0, 1, 2], [3, 4, 5]
    F = five_tail(X, sector, [A, B], pentagon)
    merges = [combine((-1, five_tail(X, sector, [A[k:]+A[:k]+B[k:]+B[:k]], pentagon)))
              for k in range(3)]
    arrivals = [6] if pentagon else [6, 10]
    w, p = wave(X, 3, 1), wave(X[3:], 3, 1)
    lo, split = Q(".82"), Q(".14")
    small = cap(w, p, lo)
    for name, E in projected(X, 3, 1, psi, [3, *arrivals], period=3):
        yield "low-"+name, [F, E, small, *merges]
    order = cap(w, p, 1)
    same = disk(w, p, lo, 1, 0, split)
    for name, E in copies(X, 6, psi, arrivals, [0, 3]):
        yield "fuse-"+name, [F, E, same, order, *merges]
    for side in (-1, 1):
        arc = disk(w, p, lo, 1, side*(Q(1, 3)+split)/2, (Q(1, 3)-split)/2)
        Y = X.copy()
        for i in range(3):
            Y[2*i] = X[i]
            Y[(2*i+side) % 6] = X[i+3]
        s = 1 if psi == sector.L else 3
        for name, E in directed(Y, 6, psi, 2, s, [0, 1], arrivals, frequency=1, support=9):
            yield f"lace-{side}-{name}", [F, E, arc, order, *merges]


def first(other):
    sector, psi = geometry(other)
    ledger(sector, other)
    X, Z = b.marks(11), sector.Z
    for name, forms in elementary(X, sector, psi, other):
        yield name, X, Z, forms
    for pentagon in (False, True):
        for name, forms in two(X, sector, psi, pentagon):
            yield f"two-{int(pentagon)}-{name}", X, Z, forms


def doubled(X, psi, side):
    assert len(X) in (9, 10, 11)
    groups = [[] for _ in range(6)]
    for i in range(3):
        groups[2*i] = [i]
        groups[(2*i+side) % 6] = [3+i, 6+i]
    w = linear(*[(Q(1, 3), times(unit(Q(-j, 3)), X[k]))
                 for j, group in enumerate(groups) for k in group])

    def score(i, j):
        return her(w, times(unit(-psi-Q(i, 3)), X[j]))

    step = 1 if psi == Q(7, 9) else -1
    assert psi == Q(6+step, 9)
    diff = []
    for q, group in enumerate(groups):
        diff.append(combine(*[(Q(1, len(group)), combine(
            (1, score(q-2, j)), (-1, score(q-2-step, j)))) for j in group]))
    gap = combine(*[(1, H) for H in diff])
    # Distribute the mismatch over the three double groups, never the singletons.
    A = {0: combine((0, gap))}
    t = 0
    for _ in range(6):
        q = (t+2) % 6
        H = combine((1, A[t]), (-1, diff[q]), (Q(len(groups[q])-1, 3), gap))
        t = (t-step) % 6
        if t in A:
            assert t == 0 and H == A[0]
        else:
            A[t] = H
    assert len(A) == 6
    for i in (0, 1):
        for q, group in enumerate(groups):
            j = group[0]
            price = combine((1, A[i]), (-1, A[(q-2) % 6]), (1, score(q-2, j)))
            if (q-i) % 6 != 2 and (len(group) == 2 or (q-i) % 6 != 2+step):
                yield f"in-{i}-{j}", combine((1, price), (-1, score(i, j)))
            if len(X) > 9:
                yield f"out-{i}-{j}", combine((1, price), (-1, score(i, 9)))


def short_after_fusion(X, psi):
    w = wave(X, 3, 1)

    def score(i, j):
        return her(w, times(unit(-psi-Q(2*i, 3)), X[j]))

    for i in range(3):
        for j in range(3):
            ref = score(j-1, j)
            if (j-i) % 3 != 1:
                yield f"in-{i}-{j}", combine((1, ref), (-1, score(i, j)))
            for k in range(3, 10):
                yield f"out-{i}-{j}-{k}", combine((1, ref), (-1, score(i, k)))


def mixed(other):
    sector, psi = geometry(other)
    X, Z = b.marks(11), sector.Z
    F = sector.cost(X, [[0, 1, 2], list(range(3, 9))], BASE)
    w, p = wave(X, 3, 1), wave(X[3:], 6, 2)
    lo, mid, hi = Q(".90"), Q("1.40"), Q("2.30")
    small, high = cap(w, p, lo), combine((-1, cap(w, p, hi)))
    for name, E in projected(X, 3, 1, psi, [3, 9], period=3):
        yield "small-"+name, X, Z, [F, E, small]
    Y = X[3:9]+X[:3]+X[9:]
    for name, E in projected(Y, 6, 1, psi, [6, 9], period=3):
        yield "high-"+name, X, Z, [F, E, high]

    sigma, weak = (1, 0) if other == 10 else (-1, 2)
    a, c, d = Q(2, 15), Q(".24"), Q(1, 3)
    fused = dict(copies(X, 9, psi, [9], [0, 3]))
    assert len(fused) == 10
    same = disk(w, p, lo, hi, 0, a)
    for name, E in fused.items():
        yield "center-"+name, X, Z, [F, E, same]
    for side in (-1, 1):
        tag = f"arc-{side}-"
        skip = f"{3 if side == sigma else 0}-wrong-{weak}"
        arc = disk(w, p, lo, hi, side*(a+d)/2, (d-a)/2)
        for name, E in fused.items():
            if name != skip:
                yield tag+name, X, Z, [F, E, arc]
        E = fused[skip]
        for l, r in ((lo, mid), (mid, hi)):
            band = tag+f"{int(100*l)}-"
            near = disk(w, p, l, r, side*(a+c)/2, (c-a)/2)
            yield band+"near", X, Z, [F, E, near]
            far = disk(w, p, l, r, side*(c+d)/2, (d-c)/2)
            if side != sigma:
                for name, H in doubled(X, psi, side):
                    yield band+"group-"+name, X, Z, [F, H, far]
            elif l == mid:
                yield band+"far", X, Z, [F, E, far]
            else:
                for name, H in short_after_fusion(X, psi):
                    yield band+"again-"+name, X, Z, [F, H, far, E]


def replay(other):
    count = 0
    for driver, filename, rows in ((first, "thirds", 225 if other == 10 else 207),
                                   (mixed, "mixed", 160)):
        table = json.loads((HERE / f"{filename}{other}.json").read_bytes())
        assert len(table) == rows
        for name, X, Z, forms in driver(other):
            count += b.check(X, Z, forms, table.pop(name))
        assert not table
    assert count == 124*(385 if other == 10 else 367)
    return count


if __name__ == "__main__":
    total = sum(replay(h) for h in (10, 11))
    print("PASS except 3+3+3: (3,10) and (3,11) at 11, 752 rows,", total, "strict checks")
