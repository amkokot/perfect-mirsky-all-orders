"""Check the order-eleven ledger, not the cited proofs."""
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")


def ledger(text, order):
    _, table = text.split("BEGIN SECTORS\n")
    rows, _ = table.split("\nEND SECTORS")
    rays = sorted({Q(k, j) for j in range(1, order+1) for k in range(j//2+1)})
    assert rays[:2] == [0, Q(1, order)] and rays[-1] == Q(1, 2)
    local, inherited = {}, {}
    for row, x, y in zip(rows.splitlines(), rays[1:-1], rays[2:], strict=True):
        a, b, d, e, M, N, source = row.split()
        d, e, M, N = map(int, (d, e, M, N))
        assert (Q(a), Q(b)) == (x, y)
        assert [d, e] == sorted([x.denominator, y.denominator]) and (y-x)*d*e == 1
        assert M == order//d*d == N//d*d and max(M, e) <= order <= N < d+e
        if N > order:
            assert N == min(d+e, M+d)-1
        assert (d, e) not in local and (d, e) not in inherited
        group = local if N == order else inherited
        group[d, e] = source
    return local, inherited


def check(text):
    local, inherited = ledger(text, 11)
    assert local == {(2, 11): "BALANCE-11", (3, 10): "TRIPLE", (3, 11): "TRIPLE",
                     (4, 9): "FOURTHS", (4, 11): "FOURTHS", (5, 7): "RELAY",
                     (6, 7): "SIXTHS-7", (6, 11): "SIXTHS-11",
                     (7, 8): "FIRST-ROOT-RATIOS", (7, 9): "FOUR-SHORTER"}
    assert inherited == {(5, 8): "RINGS-8", (5, 9): "PENTAGONS-13",
                         (5, 11): "GAP-SLOPE", (7, 10): "SEVEN-TEN-13",
                         (7, 11): "THREE-SEVENS-13", (8, 9): "EIGHT-NINE-15:2",
                         (8, 11): "EIGHT-ELEVEN-15", (9, 10): "ORDER-17:2",
                         (9, 11): "ORDER-17:1", (10, 11): "COMPATIBILITY"}
    print("PASS ledger only: initial chord + 20 sectors (10 actual-order, 10 inherited)")


if __name__ == "__main__":
    check(Path(__file__).with_name("ORDER-11.txt").read_text(encoding="ascii"))
