"""Replay the Fourier part of the short PM route. Angular results are citations."""
import argparse
from collections import Counter
import json
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import balance as b
import composition as old
import farey
import joint
import price_grid
import roots
import unified as u
from rings import crossing
from verify import Q, unit


def route(last):
    assert last in (10, 26)
    groups = farey.windows(last)
    rays = {}
    for n in range(6, last+1):
        for x, y, a, c in u.intervals(n, len(old.pairs(n))):
            d, e = sorted((a, c))
            rays[n, d, e] = x, y
    pending = rays.copy()
    prices, cuts, upper = {}, {}, {}
    for key, orders in sorted(groups.items()):
        n, d, e = key
        for m in orders:
            assert pending.pop((m, d, e)) == rays[key]
            h = min(last, old.ceiling(m, d, e))
            assert n == h - (m < h and farey.clip(h, d, e)), (m, key)
        if n == 26:
            if len(orders) > 1:
                upper[key] = orders[:-1]
        elif n <= 11 or key in ((12, 2, 11), (12, 5, 8), (13, 5, 9)):
            prices[key] = orders
        else:
            cuts[key] = orders
    assert not pending
    counts = [(len(g), sum(map(len, g.values()))) for g in (prices, cuts, upper)]
    assert counts == ([(34, 51), (0, 0), (0, 0)] if last == 10 else
                      [(35, 56), (166, 514), (81, 291)])
    print("PASS disjoint geometry (windows, incidences): Fourier, angular, to 26:", counts)
    return rays, prices, cuts, upper


def index(prices, cuts, upper):
    jobs = roots.schedule()
    roots.receipts(jobs)
    events, through = roots.layer(6, 26)
    grouped = Counter((old.ceiling(m, d, e), d, e)
                      for (_, d, e), orders in (prices | cuts).items() for m in orders)
    assert grouped == events and {k: len(v) for k, v in upper.items()} == through
    common = {k for k in jobs[1486] if k[0] < 26}
    assert common <= cuts.keys() and all(not farey.clip(*k) for k in common)
    assert (len(events.keys()-common), sum(events[k] for k in events.keys()-common)) == (160, 447)
    slots, counts = Counter(), Counter()
    labels = {22: "BACKWARD", 23: "TWO-POINT", 24: "CHAIN-ENERGY", 25: "CHAIN-ENERGY"}
    special = {12: "FIRST-ROOT-RATIOS", 14: "EIGHT-NINE-15:2", 16: "ORDER-17:2",
               18: "COMPATIBILITY", 20: "ORDER-21:6", 22: "TWO-POINT+DESCENT"}
    early = {(12, 3, 10): "DIRECT-12", (12, 4, 9): "DIRECT-12", (12, 6, 7): "SIX-SEVEN-12",
             (13, 2, 13): "NEGATIVE-PHASE-13", (13, 3, 11): "FIXED-TAIL-PHASE",
             (13, 7, 8): "THREE-NORMALS-13", (13, 7, 9): "SEVEN-NINE-COVER",
             (13, 7, 10): "SEVEN-TEN-13", **{(13, 7, e): "THREE-SEVENS-13" for e in (11, 12, 13)}}
    print("N d e    original orders    source (see PAPER.txt)")
    for key, orders in sorted((prices | cuts | upper).items()):
        n, d, e = key
        if key in prices:
            tag = "Fourier"
        elif key in upper:
            tag = "pad-to-26"
        elif key in common:
            tag = "select1486"
        else:
            h = old.ceiling(n, d, e)
            assert h == n+farey.clip(n+1, d, e) < 26
            if h > n and n in special:
                tag = special[n]
            elif n <= 13:
                tag = early.pop(key)
            else:
                tag = f"ORDER-{n}" if n <= 21 else labels[n]
        slots[tag] += 1
        counts[tag] += len(orders)
        print(f"{n:2} {d:2} {e:2}   {orders[0]:2}..{orders[-1]:2}   {tag}")
    assert not early and all(slots[tag] == 1 for tag in special.values())
    assert (slots["select1486"], counts["select1486"]) == (30, 123)
    assert slots.total() == 201+81 and counts.total() == 861
    print("PASS source index only: 35 Fourier, 30 select1486, 136 other cut, 81 to 26")


def load(packet):
    def unique(entries):
        table = dict(entries)
        assert len(table) == len(entries), ("duplicate price", packet)
        return table

    return json.loads((HERE / (packet+".json")).read_bytes(), object_pairs_hook=unique)


def source(n, d, e):
    if n <= 8:
        return "unified"
    if n == 9:
        return "unified9"
    assert n == 10
    return "long10" if d > 5 else "third10" if d == 3 else "short10"


def selected(packet, keys):
    labels = {"-".join(map(str, k)): k for k in u.SELECT if source(*k) == packet}
    tables = {}
    seen = set()
    records = load(packet)
    assert type(records) is list
    for record in records:
        assert type(record) is list and len(record) == 2
        name, price = record
        sector, part, case = name.split(":")
        assert part and case and name not in seen, name
        seen.add(name)
        key = labels[sector]
        if key in keys:
            tables.setdefault(key, {})[name] = price
    assert tables.keys() == keys.intersection(labels.values()), packet
    return tables


def certify(check, X, Z, forms, data):
    # Appendix B: bound the uncertain polynomial mass after the usual
    # shape, sign and positivity checks. W and the multipliers are raw.
    tests = check(X, Z, forms, data)
    n, k = len(X), len(forms)
    assert 6 <= n <= 13 and b.SCALE == b.v.SCALE == 10**8
    if tests == 1:
        assert len(data) == 2 and k >= 2
        w, mu = 0, sum(data)
    else:
        size = 2*n*(n-1)
        start = n*size  # W, then 2n Hermitian price matrices
        assert k and tests == n*n+len(Z) and len(data) == start+tests*k
        w = max(map(abs, data[:size]))
        mu = max(sum(data[i:i+k]) for i in range(start, len(data), k))
    assert 1000*mu + 160*w <= 10**8*b.SCALE, ("polynomial mass", mu, w)
    return tests


def replaced(covered, key, packet, table):
    if key in joint.LATE and packet != joint.LATE[key][1]:
        return set()
    names = set()
    for prefix in covered.get(key, ()):
        group = {name for name in table if name.startswith(prefix)}
        assert group and names.isdisjoint(group), (key, prefix)
        names.update(group)
    return names


def small(rays, keys, physical, covered):
    # Rebuild only the terminal cases, always at their actual order.
    pending = keys.copy()
    rows = pencils = checks = 0
    for packet in ("unified", "unified9", *u.TEN):
        tables = selected(packet, keys)
        for key, table in tables.items():
            pending.remove(key)
            n, d, e = key
            x, y = rays[key]
            a, c = x.denominator, y.denominator
            clip = n if farey.clip(n, d, e) else None
            cell = u.Cell([n], x, y, n//a*a, n//c*c, clip)
            assert cell.key == key
            omit = replaced(covered, key, packet, table)
            cases = u.long_rings if n == 10 and d > 5 else u.winners
            for name, X, Z, forms in cases(cell):
                data = table.pop(name)
                if name in omit:
                    continue
                assert 2 <= len(forms) <= {9: 46, 10: 69}.get(n, 24)
                check = u.check if len(data) == 2 else physical
                count = certify(check, X, Z, forms, data)
                checks += count
                pencils += count == 1
                rows += 1
            assert not table, key
        print("PASS", packet, len(tables), "terminal sectors", flush=True)
    assert not pending, pending
    return rows, pencils, checks


def larger(rays, keys, physical, covered):
    import fourths, order11, order12, relay, rings8, sixths, sixths7, thirteen, thirds, triple
    import verify

    # cases11 itself checks the 10-7 prerequisite and all matching pencils.
    edge = load("edge11")
    assert sum(t > 0 for k in ("mix-11", "mix-9") for t in edge[k]) == 5442
    X, Z = b.marks(11), b.corners(11)
    western = ((name, X, Z, H) for name, H in order11.cases11(edge))
    fees = load("prices")
    for name in ("10-7", "12-7", "12-9"):
        row = verify.ROWS[name]
        assert row.h in (7, 9) and 0 < row.b <= 1 and not (row.g or row.exceptions or row.singleton)
        if name != "10-7":
            assert verify.check(row, fees[name]) == row.h+2
    blocks = {
        (11, 2, 11): [("edge11", western, 145)],
        (11, 5, 7): [("relay", relay.cases(), 155)],
        (11, 6, 7): [("sixths7", sixths7.cases(), 127)],
        (11, 6, 11): [("sixths11", sixths.cases(), 34)],
        (12, 2, 11): [("edge12", order12.cases12(), 39)],
        (12, 5, 8): [("rings8", rings8.cases8(), 226)],
        (13, 5, 9): [("thirteen", thirteen.cases(), 265)],
    }
    for e in (9, 11):
        blocks[11, 4, e] = [(f"fourths{e}", fourths.cases(e), 144 if e == 9 else 142)]
    for e in (10, 11):
        blocks[11, 3, e] = [(f"thirds{e}", thirds.first(e), 225 if e == 10 else 207),
                            (f"mixed{e}", thirds.mixed(e), 160),
                            (f"triple{e}", triple.cases(e), 74)]
    assert blocks.keys() == keys
    rows = checks = 0
    for key, parts in sorted(blocks.items()):
        n, d, e = key
        x, y = rays[key]
        l, r = Q(1, n//x.denominator*x.denominator), Q(1, n//y.denominator*y.denominator)
        corners = [unit(2*x), crossing(2*y-r, r, 2*x+l, l, Q(".25")), unit(2*y)]
        for packet, cases, expected in parts:
            table = edge if packet == "edge11" else load(packet)
            omit = replaced(covered, key, packet, table)
            start = checks
            for name, basis, vertices, forms in cases:
                assert basis == b.marks(n) and vertices == corners, key
                data = table.pop(name)
                if name in omit:
                    continue
                checks += certify(physical, basis, vertices, forms, data)
                rows += 1
            kept = expected-len(omit)
            assert not table and checks-start == kept*(n*n+3), packet
            print("PASS", key, packet, kept, "retained rows", flush=True)
    return rows, checks


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--ten", action="store_true", help="standalone 6..10 proof instead")
    mode.add_argument("--index", action="store_true", help="list assignments only; needs the pinned Git rosters")
    parser.add_argument("--reference", action="store_true", help="use the slower original rational prices")
    args = parser.parse_args()
    if args.index and args.reference:
        parser.error("--index does not run price checks")
    rays, prices, cuts, upper = route(10 if args.ten else 26)
    if args.index:
        index(prices, cuts, upper)
        sys.exit(0)

    if not args.ten:
        old.five()
    assert u.phase_cover() == (337, 16)
    print("PASS common three-wave lemma: 337 products, depth 16", flush=True)
    stats, covered = joint.replay(rays, prices)
    assert joint.EARLY.keys() <= covered.keys()
    assert sum(len(covered[k]) for k in joint.EARLY) == 59
    print("PASS joint prices:", dict(stats), flush=True)
    physical = b.check if args.reference else price_grid.check
    rows, pencils, checks = small(rays, {k for k in prices if k[0] <= 10}, physical, covered)
    added = stats["matrices"] + stats["scalar"]
    if args.ten:
        assert (rows, pencils, checks) == (2110, 623, 127867)
        assert (rows+stats["waves"], checks+added) == (2144, 128719)
        print("PASS 6..10: 51 incidences, 34 sectors, 2144 rows, 128719 strict checks")
    else:
        assert (rows, pencils, checks) == (1437, 332, 88230)
        assert joint.LATE.keys() <= covered.keys()
        extra, tests = larger(rays, {k for k in prices if k[0] > 10}, physical, covered)
        assert (extra, tests) == (1996, 264801)
        assert (rows+extra+stats["waves"], checks+tests+added) == (3483, 354300)
        print("PASS Fourier: 35 sectors, 3483 rows, 354300 strict checks,",
              "plus 5442 matching pencils and 3 harmonic prerequisites. Angular and tail NOT replayed.")
    print("PASS polynomial mass <= 10^8: reconstruction error < 10^-12 per complex entry")
