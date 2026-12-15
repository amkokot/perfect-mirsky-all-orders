"""Proper prefix of length 15 at (5,12)."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import price81 as w
from fractions import Fraction as Q
assert __debug__
L=[1000,989,978,967,957,945,935,839,839,839,839,839]
w.guard(15,6,L,720,'.118','.16',Q(500,1024),Q(590,1024),Q(-1,2),Q(1,4),360)
print('PASS')
