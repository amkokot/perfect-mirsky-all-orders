from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from joint861 import Q,test
assert __debug__
for h,r,z,c in [(12,3,770,434),(12,3,780,409),(13,3,780,378),(13,4,790,378)]:
    result=test(h,r,Q(z,1000))
    assert result and result<=c
    print('PASS',h,r,z,result)
