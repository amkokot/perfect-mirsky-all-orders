"""Root-indexed inputs for ordinary PM. Geometry and accounting, not the cut proofs."""
import argparse
from collections import Counter
from hashlib import sha256
from math import gcd
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

sys.path.insert(0, str(Path(__file__).resolve().parent))
import composition as old


PIN = "0bdcfc0953a61464d492d0b83e1157a2e6f17018"


def selected(n, d, e):
    """The radial-prefix cases below 26, by true terminal order."""
    pair = d, e
    return (n == 23 and pair in {(8, 17), (12, 17), (12, 19), (12, 23)} or
            n == 24 and pair not in {(2, 23), (4, 21), (12, 13)} or
            n == 25 and pair not in {(13, 14), (13, 15)})


def events(t):
    # A new primitive root, or the forward sector at an old root.
    for j in range(1, t):
        g = gcd(j, t)
        if g == 1:
            if j == 1 or 2*j >= t:
                continue
            a = pow(j, -1, t)
            d, e = sorted((a, t-a))
            assert (d+e == t and t % d and
                    (j*d % t == 1 or j*e % t == 1))
        else:
            d = t//g
            e = t-pow(j//g, -1, d)
            assert t % d == 0 and (j//g*e+1) % d == 0
        yield t-1, d, e


def transfer(n, d, e, lo):
    """Test just the polygons added in passing from lo to the even cutoff n."""
    k = n//d
    assert n % 2 == 0 and max(k*d, e) <= lo < n < d+e
    a = -pow(e, -1, d) % d
    P = k*(e-k)*(e*e-5)
    Q = (d-1)*((k*d)**2-5)
    R = k*(d-1)*(e-k)
    for m in range(lo+1, n+1):
        i = m*a % d
        j, remainder = divmod(m+i*e, d)
        assert not remainder and 0 < i < d and 0 < j < e
        assert P*i*(d-i)+Q*j*(e-j) > R*m*m, (n, d, e, m)


def layer(first, limit):
    # Store a whole interval by its length. The right end is the key
    # order for a true event, one less for a transfer to the even gate.
    groups, through = {}, {}
    delta = Counter()
    for t in range(first+1, limit+1):
        for n, d, e in events(t):
            assert 2 <= d < e <= n < d+e and gcd(d, e) == 1
            lo = max(first, e, n//d*d)
            assert old.ceiling(lo, d, e) == n == old.ceiling(n, d, e)
            assert (n, d, e) not in groups
            groups[n, d, e] = t-lo
            delta[lo] += 1
            delta[t] -= 1
    for d, e in old.pairs(limit):
        lo = max(first, e, limit//d*d)
        if lo < limit:
            assert old.ceiling(lo, d, e) >= limit
            transfer(limit, d, e, lo)
            through[limit, d, e] = limit-lo
            delta[lo] += 1
            delta[limit] -= 1

    # Independent number of noninitial upper intervals at EVERY order.
    rays = running = 0
    for n in range(1, limit):
        rays += sum(gcd(j, n) == 1 for j in range(1, n+1))
        running += delta[n]
        if n >= first:
            assert rays % 2 == 0 and running == rays//2-1, n
    assert running+delta[limit] == 0
    return groups, through


def schedule(verbose=True):
    jobs = {1486: set(), 1459: set(), 1376: set()}
    for first, limit, expected in (
            (6, 26, (190, 570, 81, 291)),
            (26, 40, (302, 1224, 206, 1114)),
            (40, 450, (69263, 2841734, 30368, 1771006))):
        groups, through = layer(first, limit)
        totals = len(groups), sum(groups.values()), len(through), sum(through.values())
        assert totals == expected
        for key in groups:
            n = key[0]
            if n >= 26 or selected(*key):
                jobs[1486 if n < 29 else 1459 if n < 40 else 1376].add(key)
        if verbose:
            print(f"PASS {first}..{limit-1}: {totals[0]} events for {totals[1]} incidences;",
                  f"{totals[2]} transfers to {limit} for {totals[3]} (one comparison each)")
    assert {k: len(v) for k, v in jobs.items()} == {1486: 79, 1459: 253, 1376: 69263}
    return jobs


def receipts(jobs):
    # The receipts check WHICH cases are cited; not one price or sector is inferred from them.
    targets = {
        "select1486-receipt.txt": (1486, 7, "3fb86ea180af051699d7ae29e12a69fdd52d98d725f26183fa85691f0fb147cd"),
        "one1459-receipt.txt": (1459, 6, "9e638f47bd9aa791006aa44345853feb5c753933b1aa1c013b7e46edc4752ab4"),
    }
    for name, data in old.files(PIN, old.CUTS, targets).items():
        job, width, digest = targets[name]
        assert sha256(data).hexdigest() == digest, name
        rows = [tuple(map(int, row.split())) for row in data.splitlines() if not row.startswith(b"#")]
        assert all(len(r) == width and r[-2] > 0 and 0 <= r[-1] <= r[-2] for r in rows)
        keys = {r[:3] for r in rows}
        assert len(keys) == len(rows)
        if job == 1486:
            assert keys == jobs[job]
        else:
            extra = {(39, d, e) for d, e in old.pairs(39) if old.ceiling(39, d, e) >= 40}
            assert len(extra) == 206 and keys == jobs[job] | extra
        assert sum(r[-2] for r in rows if r[:3] in jobs[job]) == {1486: 4487, 1459: 5048}[job]
    print("PASS receipt keys only: select1486 79/79, one1459 253/459; no cut proofs run")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int, choices=(1486, 1459, 1376), help="print the N d e triples before APEX")
    args = parser.parse_args()
    jobs = schedule(args.emit is None)
    if args.emit is not None:
        for key in sorted(jobs[args.emit]):
            print(*key)
    else:
        print("PASS common finite inputs:", {k: len(v) for k, v in jobs.items()}, "(not replayed)")
