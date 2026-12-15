"""Check the order-ten ledger, not the cited proofs."""
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from join11 import ledger


def check(text):
    local, inherited = ledger(text, 10)
    assert local == {(2, 9): "BALANCE-10", (3, 8): "CUBIC-10",
                     (4, 7): "TEN", (5, 6): "TEN", (6, 7): "R2",
                     (7, 8): "FIRST-ROOT-RATIOS", (7, 9): "SHORTER-PROFILES"}
    assert inherited == {(3, 10): "TRIPLE", (4, 9): "FOURTHS",
                         (5, 7): "RELAY", (5, 8): "RINGS-8",
                         (5, 9): "PENTAGONS-13", (7, 10): "SEVEN-TEN-13",
                         (8, 9): "EIGHT-NINE-15:2", (9, 10): "ORDER-17:2"}
    print("PASS ledger only: initial chord + 15 sectors (7 actual-order, 8 inherited)")


if __name__ == "__main__":
    check((HERE / "ORDER-10.txt").read_text(encoding="ascii"))
