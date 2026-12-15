from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from joint861 import Q,test
assert __debug__
for h,z,cap in [(7,820,694),(8,800,609)]:
    for s in (1,2,3):
        result=test(h,s,Q(z,1000))
        assert result and result<=cap
        print('PASS',h,s,z,result)
