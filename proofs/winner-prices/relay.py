"""Exact replay of (5,7) at eleven with a forced second phase defect."""
from collections import Counter
import json
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import balance as b
from balance import Q, combine, her, linear, times, unit
from rings import Sector, directed, double_five, projected, wave
from verify import partitions


CHEAP, PAIR, BASE, FIXED = map(Q, (".089", ".11", ".4", "1.7"))


def ledger(sector):
    rates = sector.rates({(5, 2), (7, 3), (8, 3), (9, 4), (10, 4)})
    counts = Counter()
    for part in partitions(11, 11):
        rest = list(part)
        if rest[0] in (7, 8, 9, 10):
            h = rest.pop(0)
            if h == 7 and 3 in rest:
                rest.remove(3)
                h = "triple"
        elif 5 in part:
            rest.remove(5)
            h = 5
            if 5 in rest:
                rest.remove(5)
                h = "two"
        else:
            continue
        if h == 7:
            assert tuple(rest) in ((4,), (2, 2), (2, 1, 1), (1, 1, 1, 1))
        else:
            rate = {5: CHEAP, 8: CHEAP, 9: PAIR}.get(h, FIXED)
            assert all(min(rates[j]) > rate for j in rest)
        counts[h] += 1
    assert counts == {10: 1, 9: 2, 8: 3, 7: 4, "triple": 1, 5: 10, "two": 1}
    assert PAIR < BASE < min(rates[1]+rates[2][:1]+rates[4][:2]+rates[4][3:])
    assert min(rates[2][1], rates[4][2]) > PAIR


def relay(X, psi):
    w = wave(X, 10, 4)

    def score(i, j):
        return her(w, times(unit(-psi-Q(4*i, 5)), X[j]))

    first = combine((1, score(3, 4)), (-1, score(0, 4)))
    # The next row has class 3. Keep both copies of every column.
    for j in range(10):
        ref = score(j-1, j)
        if j % 5 != 4:
            yield f"in-{j}", [first, combine((1, first), (1, ref), (-1, score(3, j)))]
        yield f"out-{j}", [first, combine((1, first), (1, ref), (-1, score(3, 10)))]


def cases():
    sector = Sector(Q(2, 5), Q(3, 7), Q(".4"), order=11)
    ledger(sector)
    X, Z = b.marks(11), sector.Z
    F = sector.cost(X, [list(range(10))], FIXED)
    for name, E in projected(X, 10, 2, sector.R, [10]):
        if name != "wrong-4":
            yield "ten-"+name, X, Z, [F, E]
    for name, forms in relay(X, sector.R):
        yield "relay-"+name, X, Z, [F, *forms]

    for h, rate in ((8, CHEAP), (9, PAIR)):
        yield f"direct-{h}", X, Z, [sector.cost(X, [list(range(h))], rate)]

    H = sector.cost(X, [list(range(7))], BASE)
    differences = [linear((1, X[i]), (-1, X[i+1])) for i in (7, 9)]
    F = combine((1, H), *[((PAIR-BASE)/2, her(w, w)) for w in differences])
    for name, E in directed(X, 7, sector.L, 1, 3, [0], [7], frequency=3):
        yield "pairs-"+name, X, Z, [F, E]
    F = sector.cost(X, [list(range(7)), [7, 8, 9]], FIXED)
    for name, E in directed(X, 7, sector.L, 1, 3, [0], [7, 10], frequency=3):
        yield "triple-"+name, X, Z, [F, E]

    F = sector.cost(X, [list(range(5))], CHEAP)
    for name, E in projected(X, 5, 2, sector.R, [5]):
        yield "single-"+name, X, Z, [F, E]
    for name, forms in double_five(X, sector, FIXED, 2, sector.R, Q(".73"), Q(".06")):
        yield name, X, Z, forms


if __name__ == "__main__":
    table = json.loads((HERE / "relay.json").read_bytes())
    total = 0
    for name, X, Z, forms in cases():
        total += b.check(X, Z, forms, table.pop(name))
    assert not table and total == 155*124
    print("PASS (5,7) at 11: 22 winner partitions, 155 rows,", total, "strict checks")
