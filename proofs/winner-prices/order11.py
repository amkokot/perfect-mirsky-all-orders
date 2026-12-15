"""Exact opposite-matching, pair-exit and physical price cover for (2,11) at eleven."""
import json
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

sys.path.insert(0, str(Path(__file__).resolve().parent))
import balance as b
from balance import Q, combine, disk, her
from odd import ledger, matched, radius, ring_pair
from order12 import alt, merges


CAP11 = Q(".82")


def half(l, r, k):
    assert 0 <= l < r and k >= 2
    for j in range(k):
        yield l, r, Q(2*j+1-k, 2*k), Q(1, 2*k)


def splits11(pairs, cap):
    if pairs == ((0, 1),):
        yield from half(0, Q(".40"), 4)
        yield from half(Q(".40"), cap, 2)
    elif pairs == ((0, 1), (9, 10)):
        yield from half(0, cap, 2)
    elif pairs == ((0, 1), (2, 3), (4, 5), (6, 7), (9, 10)):
        yield from half(0, cap, 4)


def double11(X, wave):
    p, q = alt(X, 7, 2), alt(X, 9, 2)
    order = combine((1, her(q, q)), (-1, her(p, p)))
    # End of p band, then (end of q band, half-circle subdivisions).
    bands = [
        (29, []),
        (45, [(20, 0), (26, 4), (45, 6)]),
        (61, [(20, 0), (26, 4), (45, 6), (61, 6)]),
        (77, [(23, 0), (45, 5), (77, 5)]),
        (107, [(23, 0), (55, 4), (107, 4)]),
    ]
    radius(11, 7, Q(".611"), 2, Q(bands[-1][0], 100))
    l = 0
    for r, levels in bands:
        assert l < r
        R = disk(wave, p, Q(l, 100), Q(r, 100), 0, Q(1, 14))
        if not levels:
            assert not l
            yield "double-small", [R, order]
        u = 0
        for w, k in levels:
            assert u < w
            name = f"double-{l}-{u}"
            if k == 0:
                assert u == 0
                S = combine((1, her(q, q)), (-Q(w, 100)**2, her(wave, wave)))
                yield name, [R, S, order]
            else:
                for j, box in enumerate(half(Q(u, 100), Q(w, 100), k)):
                    yield f"{name}-{j}", [R, disk(wave, q, *box), order]
            u = w
        assert not levels or u == r
        l = r


def cases11(table):
    X = b.marks(11)
    excluded = set()
    yield from matched(X, 11, CAP11, table.pop("mix-11"), excluded, splits11,
                       [5, 90, 630, 1575, 945], [2, 6, 8, 4, 12])
    excluded.add((11,))

    cycles, F, _ = ring_pair(X, 9, CAP11)
    radius(11, 9, Q(".627"), 2, 1)
    R = disk(b.wave(X, 9), alt(X, 9, 2), CAP11, 1, 0, Q(1, 18))
    yield "high-9", [F, R, *merges(X, cycles, F, excluded)]
    yield from matched(X, 9, CAP11, table.pop("mix-9"), excluded, splits11,
                       [6, 78, 478, 1087, 630], [4, 8, 14, 8, 16])
    excluded.add((9, 2))

    wave = b.wave(X, 7)
    cycles = [list(range(7)), list(range(7, 11))]
    F = b.winner(X, cycles)
    extra = list(merges(X, cycles, F, excluded))
    radius(11, 7, Q(".611"), 4, Q("1.55"))
    for l, r in [(0, 32), (32, 63), (63, 88), (88, 155)]:
        R = disk(wave, alt(X, 7, 4), Q(l, 100), Q(r, 100), 0, Q(1, 14))
        yield f"four-{l}", [F, R, *extra]
    excluded.add((7, 4))

    cycles = [list(range(7)), [7, 8], [9, 10]]
    F = b.winner(X, cycles)
    extra = list(merges(X, cycles, F, excluded))
    for name, disks in double11(X, wave):
        yield name, [F, *disks, *extra]
    excluded.add((7, 2, 2))
    ledger(11, excluded, ["10-7"])


if __name__ == "__main__":
    table = json.loads((b.HERE / "edge11.json").read_bytes())
    count = 0
    for name, forms in cases11(table):
        count += b.check(b.marks(11), b.corners(11), forms, table.pop(name))
        print("PASS", name, flush=True)
    assert not table and count == 145*124
    print("PASS (2,11) at 11: 5442 spectral,", count, "strict price checks plus 10-7")
