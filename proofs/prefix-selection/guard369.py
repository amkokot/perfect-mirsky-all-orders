from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
assert __debug__
from bridge51 import *
B=P+Q(1,10**12)
r=Q('.9904')
s=Q('.974')
b=Q('1.209')
k=Q('.86')
arg=2*B*(Q(2,7)-Q(556,1024*77))-P/2
assert r*cs(arg)>s
assert (1/r+su(arg))/cs(arg)<b
assert 2*P*(Q(2,7)-Q(614,1024*77))>B/2
def verify(x,X,y,Y):
    v=max(0,X*(1+6*Y)+2*Y+3*Y*Y-3-x*y*y)
    loss=(b-x)*(b-y)**2*v/((1+x*x)*(1+y*y)**2)
    if loss<1 and (1-loss)**2*(1+x*x)*s**2*r**4>k*k:return 1
    assert max(X-x,Y-y)>Q(1,10**6)
    if X-x>=Y-y:
        m=(x+X)/2
        return verify(x,m,y,Y)+verify(m,X,y,Y)
    m=(y+Y)/2
    return verify(x,X,y,m)+verify(x,X,m,Y)
print("passed",verify(Q(0),b,Q(0),b))
