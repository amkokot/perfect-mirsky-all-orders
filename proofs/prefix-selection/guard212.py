from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from price81 import *
A=[1000,986,974,962,949,938,926,915,903,892,880,870,858,848,750,580,362,362]
for a in ([196960],[48762,22237,22237],[21915,11427,-2,-1,-1],[2862,5981,5402,-2,-2,-2,-2]):
    j=len(a)
    if j==1:assert 2*C>Q(a[0],10**5)
    else:check(a,18-j)
    cost=sum(Q(k,10**5)*(Q(i,1000)**2 if k>0 else 1) for i,k in zip(A[-j:],a))
    gain=(18-j)*(upper(j*b/(18-j))-C)
    print(j,float(cost-gain))
    assert cost>gain
guard(17,8,A[:14],740,'.645','.895','.3','.78',0,Q(1,2),378)
c=cos((P+Q(1,10**12))/17)
assert 17*(1-c)<Q(290,1000)
for j in range(1,17,2):
    mass=sum(Q(x,1000)**2 for x in (A[:16]+[580])[-j:])
    assert (c-upper(P/j))*mass>(17-j)*(1-c)
print("PASS")
