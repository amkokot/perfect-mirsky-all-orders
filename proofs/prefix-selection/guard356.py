from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
assert __debug__
from bridge51 import *
B=P+Q(1,10**12)
r=Q('.992')
s=Q('.978')
a=2*P*(Q(2,9)+Q(327,1024*117))
b=2*B*(Q(2,9)+Q(438,1024*117))
assert b<P/2 and r*sn(a)>s and cu(a)/sn(a)<Q('.16')
assert (1/r-cs(b))/sn(a)<Q('.875')
assert cu(a)<r*r
for k in (3,4):
 def bound(l,h):
    def power(i):
        if i%2==0 and l<0<h:return 0,max(l**i,h**i)
        return min(l**i,h**i),max(l**i,h**i)
    if k==3:u=3*h-l**3-1+3*power(2)[1]
    else:u=1-6*power(2)[0]+power(4)[1]+4*h-4*l**3
    return (Q('.075') if k==3 else Q('.598'))*(1+power(2)[0])**k>=(Q('.875')-l)**k*max(0,u)
 def verify(l,h):
    if bound(l,h):return 1
    assert h-l>Q(1,10**7)
    a=(l+h)/2
    return verify(l,a)+verify(a,h)
 print(k,verify(Q('-.16'),Q('.875')))
assert Q('.402')*s*r**3>Q('.38')
assert Q('.925')/(1+r**-3)>Q('.402')
print("PASS")
