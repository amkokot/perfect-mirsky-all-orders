"""Check the order-nine ledger, not the cited proofs."""
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from join11 import ledger


def check(text):
    local, inherited = ledger(text, 9)
    assert local == {(2, 9): "BALANCE-9", (3, 7): "CUBIC-9",
                     (5, 6): "CLIPPED-9", (5, 7): "PENTAGONS-9",
                     (5, 8): "PENTAGONS-9", (5, 9): "FIVE-NINE-9",
                     (6, 7): "NEXT-GAP", (7, 8): "FIRST-TRANSITION",
                     (7, 9): "SHORTER-PROFILES"}
    assert inherited == {(3, 8): "CUBIC-10", (4, 7): "TEN",
                         (4, 9): "FOURTHS", (8, 9): "EIGHT-NINE-15:2"}
    print("PASS ledger only: initial chord + 13 sectors (9 actual-order, 4 inherited)")


if __name__ == "__main__":
    check((HERE / "ORDER-9.txt").read_text(encoding="ascii"))
