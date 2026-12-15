"""Check the order-twelve ledger against all upper root rays, not the cited proofs."""
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")


def check(text):
    _, table = text.split("BEGIN SECTORS\n")
    rows, _ = table.split("\nEND SECTORS")
    rays = sorted({Q(k, j) for j in range(1, 13) for k in range(j//2+1)})
    assert rays[:2] == [0, Q(1, 12)] and rays[-1] == Q(1, 2)
    local, inherited = {}, {}
    for row, x, y in zip(rows.splitlines(), rays[1:-1], rays[2:], strict=True):
        a, b, d, e, M, N, source = row.split()
        d, e, M, N = map(int, (d, e, M, N))
        assert (Q(a), Q(b)) == (x, y)
        assert [d, e] == sorted([x.denominator, y.denominator]) and (y-x)*d*e == 1
        assert M == 12//d*d == N//d*d and max(M, e) <= 12 <= N < d+e
        if N > 12:
            assert N == min(d+e, M+d)-1
        assert (d, e) not in local and (d, e) not in inherited
        group = local if N == 12 else inherited
        group[d, e] = source
    assert local == {(2, 11): "BALANCE-12", (3, 10): "DIRECT-12", (4, 9): "DIRECT-12",
                     (3, 11): "FOUR-SHORTER", (7, 9): "FOUR-SHORTER",
                     (5, 8): "RINGS-8", (5, 9): "RINGS-9", (6, 7): "SIX-SEVEN-12",
                     (7, 8): "FIRST-ROOT-RATIOS"}
    assert inherited == {(7, 10): "SEVEN-TEN-13", (7, 11): "THREE-SEVENS-13",
                         (7, 12): "THREE-SEVENS-13", (4, 11): "CONSECUTIVE-DROPS",
                         (5, 11): "GAP-SLOPE", (5, 12): "GAP-SLOPE",
                         (8, 9): "EIGHT-NINE-15:2", (8, 11): "EIGHT-ELEVEN-15",
                         (6, 11): "THREE-COVERS", (9, 10): "ORDER-17:2",
                         (9, 11): "ORDER-17:1", (10, 11): "COMPATIBILITY",
                         (11, 12): "ORDER-21"}
    print("PASS ledger only: initial chord + 22 sectors (9 actual-order, 13 inherited)")


if __name__ == "__main__":
    check(Path(__file__).with_name("ORDER-12.txt").read_text(encoding="ascii"))
