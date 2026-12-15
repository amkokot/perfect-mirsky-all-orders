"""Audit the chord estimates, replay the 20 supplemental groups, and join the coverage ledgers."""
import hashlib
import importlib.util
import os
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

assert __debug__
ROOT = Path(__file__).resolve().parent


def module(filename):
    spec = importlib.util.spec_from_file_location(Path(filename).stem, ROOT / filename)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def read_rows(filename):
    lines = (ROOT / filename).read_text().splitlines()
    return [tuple(map(int, line.split())) for line in lines if line and not line.startswith('#')]


def audit_boxes(rows):
    standard = module('guard1421.py')
    small = module('upper1445-chord.py')
    for h, r, v, z, full, turn, scale, y in rows:
        assert 12 <= h <= 39 and 90 <= r <= 390 and 1000 <= v <= 1330 and 1000 <= z <= 1165
        assert full in (0, 1) and 0 < scale <= 1000 and 0 < y < 1000
        args = h, Fraction(r, 10), Fraction(v, 1000), Fraction(z, 1000), full
        if scale < 1000:
            assert 0 < turn <= 500 and 140 * args[1] <= 6000
            standard.angle(*args, Fraction(scale, 1000), Fraction(turn, 1000))
        else:
            assert turn == 0
        guard = small if h < 20 else standard
        assert guard.test(*args, Fraction(y, 1000), Fraction(scale, 1000)), (h, r, v, z)


def coverage(extra):
    baseline = module('small1421.py')
    roster = baseline.roster(7)
    pending = set(baseline.expected())
    short = {row[:3] for row in read_rows('gauge1439-pass.txt')}
    assert len(pending) == 259 and len(short) == 26 and len(extra) == 20
    assert short.isdisjoint(extra) and short | extra <= pending
    unresolved = pending - short - extra
    covered = [r for r in roster if r[:3] not in unresolved]
    assert len(covered) == 483 and sum(r[3] for r in covered) == 2535
    assert max(n for n, d, e in unresolved) == 28
    assert {(d, e) for n, d, e in unresolved if n == 28} == {(3, 26)}
    baseline.audit(roster, unresolved)


def main():
    args = sys.argv[1:]
    assert args in ([], ['--setup'])
    rectangles = ROOT / 'upper1445-rectangles.txt'
    source = ROOT / 'upper1445.cpp'
    for name, digest in HASHES.items():
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name
    # The static thresholds are inherited unchanged. Their full audits are in small1421.py.
    old = (ROOT / 'prefix1421.cpp').read_text()
    cur = source.read_text()
    for declaration in ('tab[][11]={', 'tall[][6]={', 'extra[][5]={', 'balanced[][6]={', 'middle[][6]={'):
        assert old.split(declaration)[1].split('};')[0] == cur.split(declaration)[1].split('};')[0]
    rows = read_rows(rectangles.name)
    assert rows == sorted(set(rows)) and len(rows) == 1000
    audit_boxes(rows)
    ledger = read_rows('upper1445-pass.txt')
    assert len(ledger) == 20 and all(len(row) == 5 for row in ledger)
    coverage({row[:3] for row in ledger})
    if args:
        print('Setup passed. Sector replay requires running without --setup.')
        return
    env = dict(os.environ, PM_READ_CERT=str(rectangles))
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / 'verify'
        subprocess.run(['g++', '-std=c++17', '-O3', '-fsanitize=undefined',
                        '-fno-sanitize-recover=all', str(source), '-o', str(exe)], check=True)
        for n, d, e, leaves, fine in ledger:
            out = subprocess.check_output([exe], input=f'{n} {d} {e}\n', text=True, env=env)
            assert out.splitlines() == [f'TOTAL 1 1 {leaves} {fine}'], (n, d, e, out)
            print(n, d, e, leaves, fine, flush=True)
    print('All 20 supplemental groups replayed.')


HASHES = {
    "upper1445.cpp": "3832b9deec64a5015e2977f88e93bd2a5be9a0b00032569bd615c6fb56865f50",
    "upper1445-pass.txt": "415cea3e645fec2da2e5d1f2d5324266855de92a94e05c335d7d5fb8934ea5b7",
    "upper1445-rectangles.txt": "d6e04b5d5874047d0a7c9c14a15675b031af9e60b29a65832ab9266b75b5165c",
    "upper1445-chord.py": "7651b7b52a91d28f70d2eca0297a56bf073b896a43c3eeb03a4e80764b0bbad0"
}
if __name__ == '__main__':
    main()
