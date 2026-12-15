"""Order 15 full-height profile guards for (4,15). Uses win from bridge764."""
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
L=[1000,988,976,964,944,932,920,908]
for f,m,z in [(780,[760],660),(780,[760,690],640),(800,[760,680],640),(810,[760,660],640),(780,[780],660),(780,[780,680],640),(780,[800,660],640),(780,[800,680],630),(780,[800,700],620),(780,[810,660],630),(780,[],680),(780,[720],670),(780,[760,710],640),(780,[770,740],630),(810,[760,710],630)]:
    guard(15,3,L+[max([f]+m)]*4+m,z,'.835','.888',Q(400,1024),Q(530,1024),Q(1,4),Q(1,4))
print('PASS')
