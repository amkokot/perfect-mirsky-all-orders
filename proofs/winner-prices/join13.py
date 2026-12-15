"""Order-thirteen sector accounting only, not a replay of the named proofs."""
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")


def check(text):
    _, table = text.split("BEGIN SECTORS\n")
    rows, _ = table.split("\nEND SECTORS")
    a, b, c, d = 0, 1, 1, 13
    local, inherited = {}, {}
    for row in rows.splitlines():
        assert 2*c < d
        k = (13+b)//d
        a, b, c, d = c, d, k*c-a, k*d-b
        left, right, u, v, m, n, source = row.split()
        u, v, m, n = map(int, (u, v, m, n))
        assert (Q(left), Q(right)) == (Q(a, b), Q(c, d))
        assert b*c-a*d == 1 and [u, v] == sorted([b, d])
        assert m == 13//u*u == n//u*u and max(m, v) <= 13 <= n < u+v
        assert n == min(u+v, m+u)-1
        assert (u, v) not in local and (u, v) not in inherited
        group = local if n == 13 else inherited
        group[u, v] = source
    assert (c, d) == (1, 2)
    assert local == {(2, 13): "NEGATIVE-PHASE-13", (3, 11): "FIXED-TAIL-PHASE",
                     (5, 9): "PENTAGONS-13", (7, 8): "THREE-NORMALS-13",
                     (7, 9): "SEVEN-NINE-COVER", (7, 10): "SEVEN-TEN-13",
                     (7, 11): "THREE-SEVENS-13", (7, 12): "THREE-SEVENS-13",
                     (7, 13): "THREE-SEVENS-13"}
    assert inherited == {(3, 13): "ORDER-14", (4, 11): "CONSECUTIVE-DROPS",
                         (5, 11): "GAP-SLOPE", (5, 12): "GAP-SLOPE",
                         (5, 13): "FIVE-THIRTEEN-FOURTEEN", (4, 13): "FIVE-COVERS",
                         (8, 9): "EIGHT-NINE-15:2", (8, 11): "EIGHT-ELEVEN-15",
                         (8, 13): "FIVE-COVERS", (6, 11): "THREE-COVERS",
                         (6, 13): "SEVEN-17", (9, 10): "ORDER-17:2",
                         (9, 11): "ORDER-17:1", (9, 13): "MISSING-MASS",
                         (10, 11): "COMPATIBILITY", (10, 13): "ORDER-19",
                         (11, 12): "ORDER-21", (11, 13): "HULL-RETURN",
                         (12, 13): "TWO-POINT"}
    print("PASS ledger only: initial chord + 28 sectors (9 actual-order, 19 inherited)")


if __name__ == "__main__":
    check(Path(__file__).with_name("ORDER-13.txt").read_text(encoding="ascii"))
