"""Order 15 full-height profile guards for (5,11). Uses win from bridge764."""
from pathlib import Path
import hashlib
from fractions import Fraction as Q
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import bridge764 as w
assert __debug__
P=w.P
def guard(h,r,L,z,p,q,tl,tu,delta,rate):
    a=Q(delta)+Q(rate)*Q(tl)
    b=Q(delta)+Q(rate)*Q(tu)
    c=w.cs((P+Q(1,10**12))/h)
    s=w.sn(P/h)
    def ratio(x,out):
        x=abs(x)
        assert x<Q(1,2)
        return w.su(2*x*(P+Q(1,10**12))/h)/s if out else c*w.sn(2*x*P/h)/w.su((P+Q(1,10**12))/h)
    p,q=Q(p),Q(q)
    assert 2*p-1<(-ratio(a,True) if a<0 else ratio(a,False))
    assert 2*q-1>(ratio(b,True) if b>0 else -ratio(b,False))

    Y,D=w.win(L+[z]*(h-len(L)),r,p,q)
    assert Y<=4*s*min(p,1-q)
    print(h,r,L[-1],z,float(Y),float(D))

L=[1000,987,974,961,948,934,921]
for low,p,vals in [(435,'.112',[685,670,660,660,650]),(485,'.125',[675,665,655,650,635]),(525,'.135',[670,660,645,640,630]),(560,'.145',[670,655,640,635,620])]:
    for (f,m),z in zip([(820,[]),(820,[770]),(820,[770,700]),(820,[770,700,660]),(835,[780,720,670])],vals):
        guard(15,12,L+[f]*4+m,z,p,'.19',Q(low,1024),Q(670,1024),Q(-1,2),Q(3,11))
print('PASS')
