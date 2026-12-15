from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from bridge51 import *
assert __debug__
B=P+Q(1,10**12)
r=Q('.992')
s=Q('.727')
c=Q('.668')
assert r*sn(P*(Q(1,4)+Q(583,1024*44)))>s
assert r*cs(B*(Q(1,4)+Q(645,1024*44)))>c
for i in range(100):
    y=Q(i,100)
    C=c+y+Q(1,100)
    limit=(1-y)**2/((c+y)**2+s**2)
    t=max(0,min(limit,(c*C-s**2)/(C*C+s**2)))
    assert t<c/C
    assert (c-t*C)**2+(s*(1+t))**2>Q('.94')**2/r**2,i
print("PASS")
