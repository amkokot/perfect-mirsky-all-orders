"""Exact checks for VERTEX-LOSS and STEP-TILT. Run guard546 as a dependency."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from guard546 import *
for u,v,z in [(212,138,1556),(210,206,1359)]:
    assert positive([floor(F*(c+Q(a,10000))) for a in [u,u,v,v]+[0]*8+[z,z]],14*B)
for k,z in [(3,1280),(5,478)]:
    assert c-cosq(2*P/k-P/15)-ERR>Q(z,1000)
assert 2*sinq(7*P/60)+ERR<Q(76,100)
for i in range(508,555):
    d0=2*P*i/(14*1024)
    d1=2*P*(i+1)/(14*1024)
    b=(Q(10000,9864)**3-cosq(d1)+ERR)/(sinq(d0)-ERR)
    assert b<Q(32,100) and (1+b*b)*Q(95,100)**2<1
assert Q(81,100)**2*(1+Q(73,100)**2)>1
z=Q(28,100)
assert (z*z-z**4/2)/2>Q(134,1000)*z
print("PASS slope")
prove(10,3,14,4,[(1,1,102),(1,2,155),(1,5,225),(2,1,121),(5,1,137)])
prove(11,3,14,4,[(1,1,113),(1,2,168),(1,5,238),(2,1,137),(5,1,159)])
prove(13,4,14,4,[(1,1,266),(1,2,358),(1,5,455),(2,1,353),(5,1,445)])
L=[1000,986,972,958,944,930,916,840,840,840]
w.guard(14,4,L,760,'.08','.16',Q(456,1024),Q(722,1024),Q(-1,2),Q(1,5),398)
for i in [456,722]:
    T=2*P*(Q(2,7)+Q(i,1024*70))
    assert cosq(T)-ERR>-Q(30,100)
    assert Q(985,1000)*(-cosq(2*T-2*P)-ERR)>Q(80,100)
    for k,j in [(10,3),(11,3),(13,4),(14,4)]:
        assert abs(k*T-2*P*j)+ERR<2
print("PASS step")
