"""Check the cross-branch accounting in COMPOSITION.txt, not the cited proofs."""
import ast
from fractions import Fraction as Q
import gzip
from hashlib import sha1, sha256
from io import BytesIO
from itertools import accumulate, permutations
import json
from math import gcd, prod
import os
from pathlib import Path
import re
import subprocess
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

HERE = Path(__file__).resolve().parent
CUTS = "notes/stopped-angular-cuts/"
INDEX = "6652062d59c46fc370e53e42078102bb5b6d86e8b2fcc9350b8f58d90d02b076"


def blobs(refs):
    """Read immutable inputs without checking out trees or executing historical code."""
    query = "".join(ref + "\n" for ref in refs)
    stream = BytesIO(subprocess.check_output(
        ["git", "--no-pager", "--no-replace-objects", "cat-file", "--batch"],
        input=query.encode("ascii"), env=dict(os.environ, GIT_NO_LAZY_FETCH="1")))
    result = []
    for ref in refs:
        header = stream.readline().split()
        assert len(header) == 3 and header[1] == b"blob", (ref, header)
        data = stream.read(int(header[2]))
        assert data and stream.read(1) == b"\n", ref
        result.append(data)
    assert not stream.read()
    return result


def files(pin, directory, names):
    data = blobs([pin + ":" + directory + name for name in names])
    return dict(zip(names, data, strict=True))


def pairs(n, limit=None):
    return {(d, e) for d in range(2, n if limit is None else limit + 1)
            for e in range(max(d + 1, n - d + 1), n + 1) if gcd(d, e) == 1}


def ceiling(n, d, e):
    return min(d + e, n - n % d + d) - 1


def index(text):
    def table(name):
        _, block = text.split("BEGIN " + name + "\n")
        rows, _ = block.split("\nEND " + name + "\n")
        return [row.split() for row in rows.splitlines()]

    sources, orders = table("PINS"), table("ORDERS")
    pins = dict(sources)
    assert len(pins) == len(sources) and all(re.fullmatch("[0-9a-f]{40}", x) for x in pins.values())
    assert orders[-1] == ["450", "*", "=", "-", "VG", "A:Theorem-6"]
    totients = [sum(gcd(i, j) == 1 for j in range(1, i + 1)) for i in range(450)]
    roots = list(accumulate(totients))
    first, count, entries = 1, 0, {}
    for lo, hi, relation, census, source, path in orders[:-1]:
        a, b = int(lo), int(hi)
        assert first == a <= b < 450, (first, a, b)
        for n in range(a, b + 1):
            assert relation == ("<" if n == 5 else "="), n
        if a >= 9:
            assert int(census) == sum(roots[n] // 2 for n in range(a, b + 1)), (a, b)
            count += int(census)
        else:
            assert census == "-" and b < 9
        if a >= 7:
            entries[a, b] = pins[source] + ":" + path
        first = b + 1
    assert first == 450 and count == 4616357
    # Bind even a syntactically valid substitution of one proof for another.
    normalized = "\n".join(" ".join(r) for r in sources + orders)
    assert sha256(normalized.encode("ascii")).hexdigest() == INDEX, "changed proof index"
    notes = dict(zip(entries, blobs(list(entries.values())), strict=True))
    blobs([pins["map"] + ":" + CUTS + "map1215.py",
           pins["prior255"] + ":notes/ordinary-255-west-reduction/PROOF.txt"])
    print(f"PASS disjoint order index: {count} representatives at 9..449 including 441 first chords")
    return pins, notes


def five():
    rows = ("02000", "00200", "10010", "10001", "00011")
    matrix = [list(map(int, row)) for row in rows]
    assert all(sum(row) == 2 for row in matrix) and all(sum(col) == 2 for col in zip(*matrix))
    # det(2zI-2A) has degree five, so six integer evaluations suffice.
    for z in range(-2, 4):
        det = 0
        for p in permutations(range(5)):
            inversions = sum(p[j] > p[i] for i in range(5) for j in range(i))
            det += (-1)**inversions * prod(2*z*(i == j) - matrix[i][j] for i, j in enumerate(p))
        assert det == 8*(z-1)*(4*z**4 + 2*z**3 + z**2 - z - 1)
    x, y, r = Q("-0.2793"), Q("0.7635"), Q("0.0005")
    # Complex Horner evaluation of q and q' over rational pairs.
    a = b = da = db = Q(0)
    for k in (4, 2, 1, -1, -1):
        da, db = x*da - y*db + a, x*db + y*da + b
        a, b = x*a - y*b + k, x*b + y*a
    assert x*x + y*y < 1 and abs(a) + abs(b) < Q(1, 1000) and db < -5
    assert Q(1, 1000) + 31*r**2 + 18*r**3 + 4*r**4 < 5*r
    assert -280 < 1000*(x-r) and 1000*(x+r) < -278 and 1000*(y-r) == 763
    assert 763 > 722 and 3*763**2 > 1280**2
    assert 2236**2 < 5000000 < 2237**2 and 3804**2 < 10000000 + 2000*2236
    assert 3804*763 > 722*2237 + 1278000
    print("PASS 5: exceptional matrix, characteristic polynomial and rational disk bounds")


def cover(intervals, start=Q(0), end=Q(1)):
    cursor = start
    for left, right in sorted(intervals):
        assert start <= left < right <= end and left <= cursor, (left, right, cursor)
        cursor = max(cursor, right)
    assert cursor == end, (cursor, end)


def seven(pins):
    driver, roster, front = blobs([
        pins["base7"] + ":experiments/order-seven-east-finish.py",
        pins["fixed7"] + ":notes/wpb-verifier/families.json",
        pins["front7"] + ":notes/seven-east-frontier/east.json.gz"])
    ledger, = [ast.literal_eval(t.value) for t in ast.parse(driver).body
               if isinstance(t, ast.Assign) and isinstance(t.targets[0], ast.Name)
               and t.targets[0].id == "ledger"]
    bank = json.loads(roster)
    assert bank["ledger_blob"] == sha1(f"blob {len(driver)}\0".encode() + driver).hexdigest()
    files(pins["fixed7"], "notes/wpb-verifier/",
          ("east7.py", "wpb_core.py", "verify_packets.py", "split_check.py", "replay_certs.py"))
    old, eight = (set(map(tuple, bank[k])) for k in ("inherited55", "eight"))
    assert len(old) == 55 and len(eight) == 8 and not old & eight
    assert old | eight == {(k, j) for k, ids in ledger.items() for j in ids}
    panels = {(f, key): [] for f in (1, 2, 3) for key in eight}
    for key in eight:
        panels[1, key].append((Q(0), Q(1, 2)))  # inherited first half-chord
    segments = ["east-extension", "east-refit", "east-wide", "east-seven-eighths",
                "east-twenty-nine-thirty-seconds", "square-reverse-half",
                "square-three-quarters", "square-thirteen-sixteenths"]
    switches = ["pentagon-switch", "middle-face", "square-switch"]
    names = [s + ".json.gz" for s in segments]
    data = files(pins["east"], "notes/block-256-271/order7-", names +
                 [s + tail for s in switches for tail in ("/unsplit.json.gz", "/867/tree.json")])
    packets = [json.loads(gzip.decompress(x)) for x in [front, *(data[s] for s in names)]]
    for face, name in enumerate(switches, 1):
        tree = json.loads(data[name + "/867/tree.json"])
        assert (tree["k"], tree["j"], tree["face"]) == (5, 867, face)
        assert "region" not in tree
        packets.append(json.loads(gzip.decompress(data[name + "/unsplit.json.gz"])) +
                       [dict(tree, region="face")])
    for packet in packets:
        assert len(packet) == 8 and {(r["k"], r["j"]) for r in packet} == eight
        for r in packet:
            key = r["k"], r["j"]
            region = r["region"]
            if region == "east":
                assert key == (5, 866)
                for f in (1, 2, 3):
                    panels[f, key].append((Q(0), Q(1)))
                continue
            lo, hi = Q(r["lo"]), Q(r["hi"])
            if region == "face3-reverse":
                panels[3, key].append((1 - hi, 1 - lo))
            else:
                assert region in ("face", "stretch")
                panels[1 if region == "stretch" else r["face"], key].append((lo, hi))
    for intervals in panels.values():
        cover(intervals)
    print("PASS 7: 55+8 catalogue, three face joins for the eight (packet scopes only)")


def partitions(n, cap):
    if n == 0:
        yield ()
    for c in range(1, min(n, cap) + 1):
        for rest in partitions(n - c, c):
            yield (c, *rest)


def eight(pins):
    base = pins["cold8"] + ":notes/pm-uniform/evidence/"
    sides, report, manifest = blobs([base + "coverage8-snapshot.json", base + "pm8-whole/replay8.json",
                                      base + "pm8-whole/MANIFEST-pm8-whole.json.gz"])
    assert sha256(report).hexdigest() == "f6ca04584acc2a2bdf4aca1bb43f0e01f7bd00bfc5005f039c78f7f17e42f174"
    assert sha256(manifest).hexdigest() == "712accd354da6e56e7c9cc25b58d0be54c515ca850861538297e50f851c336bb"
    record, meta = json.loads(report), json.loads(gzip.decompress(manifest))
    assert record["n"] == meta["n"] == 8 and meta["replay"] == "replay8.json"
    assert len(meta["members"]) == meta["files"] == 108162
    assert sum(size for size, _ in meta["members"].values()) == meta["bytes"] == 295226961
    assert all(re.fullmatch("[0-9a-f]{64}", h) for _, h in meta["members"].values())
    assert record["failed"] == [] and record["all_faces_complete"]
    assert [record[k] for k in ("certs", "families", "trees")] == [[264, 264], [56, 56], [21, 21]]
    types = list(partitions(8, 8))
    assert len(types) == 22 and len(record["faces"]) == 21
    eligible = []
    # Use only side labels from the earlier snapshot, never its coverage flags.
    for i, (side, face) in enumerate(zip(json.loads(sides)["faces"], record["faces"], strict=True), 1):
        assert side["face"] == face["face"] == i and face["complete"] and face["proved"] == [["0", "1"]]
        k, m = side["side"]
        eligible.append(sum(any((m*c//k + 1)*k < (m+1)*c for c in part) for part in types))
    assert eligible == [0, 6, 1, 11, 2, 10, 4, 15, 6, 10, 11, 12, 10, 5, 10, 4, 15, 17, 12, 16, 4]
    assert sum(eligible) == 181
    print("PASS 8: 181/462 eligible, 21 full receipt intervals; manifest only, NOT a corpus replay")


def winners(pins):
    names = [f for n in range(9, 14) for f in (f"ORDER-{n}.txt", f"join{n}.py")]
    for name, data in files(pins["winners"], "notes/winner-prices/", names).items():
        assert (HERE / name).read_bytes() == data, name
    sys.path.insert(0, str(HERE))
    import join9, join10, join11, join12, join13

    actual, applied = {}, {}
    for n, module in enumerate((join9, join10, join11, join12, join13), 9):
        text = (HERE / f"ORDER-{n}.txt").read_text(encoding="ascii")
        module.check(text)
        local, inherited = join11.ledger(text, n)
        assert local.keys() | inherited.keys() == pairs(n)
        actual[n] = local
        applied[n] = local | inherited
    assert sum(map(len, actual.values())) == 44 and sum(map(len, applied.values())) == 98

    # Reconstruct the map1215 exclusions, independently of the chosen proofs.
    done = {(9, 5, 9), (12, 3, 10), (12, 4, 9), (12, 6, 7), (13, 7, 8)}
    done.update((13, 7, e) for e in range(10, 14))
    earlier = {(10, 5, 8), (12, 3, 11), (9, 6, 7), (10, 6, 7)}
    earlier.update((n, 7, e) for n in range(9, 13) for e in (8, 9))
    earlier.update((n, 5, 9) for n in (10, 11))
    gaps, targets = set(), set()
    for n in range(9, 14):
        for d, e in pairs(n):
            top = ceiling(n, d, e)
            if top > 13 or (top, d, e) in done or (n, d, e) in earlier:
                continue
            targets.add((top, d, e))
            gaps.add((n, d, e))
            source = 12 if (n, d, e) == (12, 5, 9) else top
            assert applied[n][d, e] == actual[source][d, e]
    assert len(gaps) == 31 and len(targets) == 23 and targets <= gaps
    print("PASS 9..13: 98 noninitial, 31 original gaps, 23 grouped targets")


def high_counts(first, last):
    groups = set()
    incidences = 0
    for n in range(first, last + 1):
        for d, e in pairs(n):
            if d >= 16:
                groups.add((d, e, n // d))
                incidences += 1
    return incidences, len(groups)


def stopped(pins, notes):
    files(pins["cuts"], CUTS, [f"ORDER-{n}.txt" for n in range(15, 22)])
    for n, count in enumerate((9, 10, 7, 13, 8, 14, 13, 15, 10), 14):
        inherited = {p for p in pairs(n) if ceiling(n, *p) > n}
        assert inherited <= pairs(n + 1) and len(pairs(n) - inherited) == count
    drivers = ("two22", "stride22", "negative22", "reverse22", "fifth22", "turn23", "odd24", "odd25")
    logs = {s: s + ("-receipts.log" if s.startswith("odd") else "-receipts.txt") for s in drivers}
    names = [f for s in drivers for f in (s + ".cpp", s + ".py", logs[s])]
    inputs = files(pins["cuts"], CUTS, names + ["DESCENT.txt", "ROTATION.txt"])
    sources = {"two22": inputs["DESCENT.txt"], "stride22": inputs["ROTATION.txt"],
               "negative22": notes[22, 22], "reverse22": notes[22, 22], "fifth22": notes[22, 22],
               "turn23": notes[23, 23], "odd24": notes[24, 25], "odd25": notes[24, 25]}
    paid = {n: set() for n in range(22, 26)}
    for s in drivers:
        stamps = [sha256(inputs[s + ext]).hexdigest() for ext in (".cpp", ".py")]
        records = []
        for line in inputs[logs[s]].splitlines():
            assert line.startswith(b"receipt ")
            row = json.loads(line[8:])
            n, d, e = row["pair"]
            assert n == int(s[-2:]) and (d, e) not in paid[n]
            assert row["pin"] == stamps and row["paid"] > 0 and row["residual"] == []
            paid[n].add((d, e))
            records.append(row)
        summary = json.dumps(sorted(records, key=lambda r: r["pair"]), sort_keys=True)
        total = sum(r["paid"] for r in records)
        suffix = f" {s[-2:]} {len(records)} {total} {sha256(summary.encode()).hexdigest()}"
        assert any(line.endswith(suffix.encode()) for line in sources[s].splitlines()), s
    assert paid[22] == {p for p in pairs(22) if ceiling(22, *p) == 22}
    assert all(paid[n] == pairs(n) for n in (23, 24, 25))

    expected = {}
    for (a, b), note in notes.items():
        if not 26 <= a <= 149:
            continue
        lines = note.decode().splitlines()
        rows = lines[lines.index(f"range {a} {b}") + 1:lines.index(f"complete {a} {b}")]
        for line in rows[1:3]:
            name, digest = line.split()
            assert name not in expected
            expected[name] = digest
        upper, groups = high_counts(a, b)
        assert rows[3] == f"upper incidences {upper}"
        assert int(rows[4].split()[0]) == groups
        for line in rows[4::2]:
            targets, leaves, open_leaves, open_targets, digest = line.split()
            assert 0 < int(targets) <= int(leaves) and open_leaves == open_targets == "0"
            assert len(digest) == (12 if a < 40 else 64) and re.fullmatch("[0-9a-f]+", digest)
        for start, label, row in zip(range(a, b + 1, 5), rows[5::2], rows[6::2], strict=True):
            assert label == f"lower from {start}"
            assert int(row.split()[0]) == sum(len(pairs(n, 15)) for n in range(start, min(start + 5, b + 1)))
    for name, data in files(pins["cuts"], CUTS, expected).items():
        assert sha256(data).hexdigest() == expected[name], name
    assert len(expected) == 32
    review = notes[150, 254].decode().splitlines()
    for a, b in ((150, 159), (160, 254)):
        row, = [line.split() for line in review if line.strip().startswith(f"{a}..{b} ")]
        low = sum(len(pairs(n, 15)) for n in range(a, b + 1))
        assert tuple(map(int, row[1:5])) == (b - a + 1, low, *high_counts(a, b))
    print("PASS 14..254: descent counts, 283 pair receipts, 16 paired range records and review census")


def campaign(data, first, last, limit):
    rows = [json.loads(line) for line in data.splitlines()]
    roster = {(r["n"], r["d"], r["e"]): r for r in rows}
    assert len(rows) == len(roster)
    assert roster.keys() == {(n, *p) for n in range(first, last + 1) for p in pairs(n, limit)}
    for (n, d, e), row in roster.items():
        assert row["kind"] in ("published", "direct", "transfer", "unresolved")
        if row["kind"] == "transfer":
            if first == 256:
                assert row["source"] == n + 1
            else:
                # join-campaign.py uses the preceding (n+1) result implicitly.
                assert "source" not in row and d != 2
            assert (d, e) in pairs(n + 1, limit)
            if n < last:
                assert roster[n + 1, d, e]["kind"] != "unresolved"
    return {key for key, r in roster.items() if r["kind"] == "unresolved"}


def centers(pin):
    base = pin + ":notes/pm2-cluster-handoff-20261208/horizon-"
    manifest, recovery, report = blobs([base + "frozen-manifest-20261208a.json",
                                        base + "frozen-archive-20261208a.json",
                                        base + "final-central-joins-20261208.json"])
    archive, joins = json.loads(recovery), json.loads(report)
    assert sha256(manifest).hexdigest() == archive["recovery_sha256"]
    assert archive["sha256"] == "61712ec88f7090958e34af1db3a019d3f4c0e693702cad4ca018f16a6c6f17f1"
    assert archive["sha256"] in joins["basis"] and joins["all10_central_bands_complete"]
    groups = {(n, e): [] for n in range(256, 261) for e in range(n-2, n+1) if e % 3}
    positive = json.loads(manifest)["positive"]
    assert len({row["scientific_result_sha256"] for row in positive}) == len(positive) == joins["positive_records"] == 112
    for row in positive:
        c = row["case"]
        groups[c["n"], c["e"]].append((Q(c["l"]), Q(c["u"])))
    assert len(joins["pairs"]) == len(groups) == 10
    for row in joins["pairs"]:
        assert row["d"] == 3 and row["planned_central_band_complete"]
        assert row["certified_union"] == [["3/20", "16/25"]]
        cover(groups.pop((row["n"], row["e"])), Q(3, 20), Q(16, 25))


def upper(pins, notes):
    centers(pins["pm2"])
    small, large, lowzip, highzip = blobs([
        pins["bridge"] + ":notes/block-256-271/sectors.jsonl",
        pins["cuts"] + ":notes/block-270-303/campaign-270-286.jsonl",
        pins["low"] + ":notes/pm-whole-orders-320-381/next-low/next-low-proof.zip",
        pins["high"] + ":notes/pm-whole-orders-382-413/low/low-rebuild-proof.zip"])
    debt = campaign(small, 256, 271, 9)
    replacements = {(n, d, e) for n in range(256, 264) for d, e in pairs(n, 9)
                    if d in (3, 6) or (d == 5 and n <= 259)}
    replacements |= {(258, 4, 255), (256, 7, 250), (256, 7, 251), (256, 7, 253), (256, 7, 254),
                     (257, 7, 251), (257, 7, 253), (257, 7, 254), (257, 7, 255)}
    replacements.update((258, 7, e) for e in range(253, 259))
    assert len(debt) == 63 and debt == replacements
    overlap = campaign(large, 270, 286, 8)
    assert len(overlap) == 5 and overlap.isdisjoint(debt) and {n for n, _, _ in overlap} == {270, 271}
    assert sha256(lowzip).hexdigest() == "49f550621cd574fed8640a27f9b903f8faa4377a07f6945437fdda8498816851"
    assert sha256(highzip).hexdigest() == "13db86eef27549362905c5eca1966c8a386fe2a70754997a4e9d59ca613be9a5"
    for n in range(414, 419):
        assert len(pairs(n, 17)) == 95 and len(pairs(n, 36)) == 395
        row, = [line.split() for line in notes[414, 418].splitlines() if line.startswith(f"  {n}  ".encode())]
        assert int(row[5]) == len(pairs(n)) - 395 and int(row[-1]) > 0
    print("PASS upper index: 10 cubic joins, both campaign rosters, two ZIP hashes, five splice counts")


def check(text):
    pins, notes = index(text)
    five()
    seven(pins)
    eight(pins)
    winners(pins)
    stopped(pins, notes)
    upper(pins, notes)
    print("PASS accounting only: 448 equality orders through 449, exception 5, external tail >=450")


if __name__ == "__main__":
    check((HERE / "COMPOSITION.txt").read_text(encoding="ascii"))
