from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
assert __debug__
from bridge51 import *
B=P+Q(1,10**12)
assert 2*P*(Q(2,7)-Q(8,770))>B/2
u=2*B*(Q(2,7)-Q(4,770))-P/2
assert Q('.988')*cs(u)>Q('.96')
assert (Q(1)/Q('.988')+su(u))/cs(u)<Q('1.25')
assert Q('.988')**3*Q('.80')>Q('.76')
# bound projection in homogeneous rational parameter
def test(l,h):
    return Q(1,5)*(1+l*l)**3 >= (Q('1.25')-l)**3*max(0,3*h-l**3-Q(5,2)*(1-3*h*h))
def verify(l,h):
    if test(l,h):return 1
    assert h-l>Q(1,10**7)
    a=(l+h)/2
    return verify(l,a)+verify(a,h)
print("passed",verify(Q(0),Q(5,4)))
