"""Parity test at order 20. Run beside price81, bridge51 and local_grid."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from price81 import w,P,Q,guard
import local_grid as grid
B=(P+Q(1,10**12))/20
b=P/20
C=w.cs(B)
A=[1000,989,979,970,960,950,940,931,921,912,903,894,884,876,867,858,784]
def check(v):
    n=len(v)
    a=[2*(C-Q(x,10**5)) for x in v]
    def path(seq):
        x,y=0,1
        for c in seq:x,y=y,c*y-x
        return y
    seq=a[::2]+a[1::2][::-1]
    assert all(path(seq[:j])>0 for j in range(1,n))
    assert path(seq)-path(seq[1:-1])-2*w.cu((20-n)*b)>0
def deficit(n):return C-w.cu((20-n)*b/n)
def cost(v,low,z=1000):
    check(v)
    return sum(Q(x,10**5)*Q(l if x>=0 else u,1000)**2 for x,l,u in zip(v,low[-len(v):],[1000]*(len(v)-1)+[z]))
def gain(l):return -(20-l)*deficit(20-l)
for l in (1,3,5,7,9):
    assert max(gain(i) for i in range(l,10,2))==gain(l)
    assert deficit(l)*(Q(7377,1000) if l==9 else l*Q(85,100)**2)>gain(l)
    print(l, float(gain(l)))
assert deficit(1)*Q(345,1000)**2>gain(1)
base=A+[620,345,345]
for v in ([61402,-1,-1],[20054,14738,3815,-2,-2],[2938,5867,7468,3081,-2,-2,-2]):
    assert cost(v,base)>gain(len(v))
assert deficit(9)*sum(Q(x,1000)**2 for x in A[:9])>gain(9)
for t,p,u,z,v in [
    (78,39,880,870,None),
    (100,50,875,822,None),
    (180,90,861,750,[1838,617,-2,-2,-1,3840,6858,-2,-9015]),
    (220,110,852,735,[1793,672,198,276,-1,3674,7028,-1,-9690]),
    (280,140,833,720,[1729,606,258,1318,803,2589,5995,-2,-9346]),
    (315,160,822,710,[1690,567,218,1921,1411,1980,5375,-2,-9279]),
    (390,200,620,700,[1602,475,123,3340,4331,-1,-1,-2,-5855])]:
    guard(20,10,[max(x,z,u) for x in A+[u]],z,Q(p,1000),Q('.53'),Q(t,1000),1,Q(-1,2),Q(10,19),0)
    if v:
        margin=cost(v,[max(x,u) for x in A]+[u,345,345],z)-gain(9)
        print('margin',t,float(margin))
        assert margin>0
for z,p,q,t,h in [(700,'.68','.85','.39','.68'),(760,'.58','.93','.18','.85')]:
    guard(19,9,A,z,p,q,t,h,0,Q(1,2),350)
# Proper negative real side at the right end, without projection restrictions.
assert 10 in grid.allowed(19,Q('.9'))
s=w.su((P+Q(1,10**12))/19)
assert 19*(1-w.cs((P+Q(1,10**12))/19))<Q('.35')
# Directly bound the constants used in LOCAL-GRID.
b=grid.R/19
s=b-b**3/6+b**5/120
sl=grid.P/19-b**3/6
z=Q('.9')
cap=Q('1.4')
for _ in range(5):
    J=Q(1,2)-(cap**2+2*b*cap+3*b*b)/24
    x=grid.up(s*grid.sqrt(Q(19))*(grid.sqrt(1/z)-1)/J)
    cap=min(cap,b+x)
D=x*grid.sqrt(Q(19**2-1,12*19))
H=grid.up(((1-z)/2+D**2/6)*x*grid.sqrt(Q(1,19))/(2*sl*z*(1-D**2/2)))
W=grid.up(D+H)
assert b*b/2+W*W/2+s*grid.sqrt(Q(19))*(x/(2*sl)+grid.sqrt(Q(19))*H)<Q('.35')
print('PASS')
