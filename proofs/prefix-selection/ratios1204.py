"""Direct ratio inputs in the first-root intervals."""
from fractions import Fraction as Q
from math import factorial
P=Q(3141592653589793,10**15)
E=Q(1,10**11)
assert __debug__
def cos(x):
    x=(x+P)%(2*P)-P
    return sum((-1)**i*x**(2*i)/factorial(2*i)for i in range(16))
def sin(x):return cos(P/2-x)
for d,H,w,r,b in [(7,7,830,9770,9009),(6,12,970,9780,9659),
                  (6,6,980,9648,8660),(5,10,1114,9650,9510),
                  (5,5,1166,9420,8090)]:
    J=d+1
    L=2*P/d-P/H
    R=3*P/J
    w=Q(w,1000);r=Q(r,10000)
    assert L<w<R
    assert cos(P/H)*sin(R-w)+cos(P/J)*sin(w-L)>r*sin(R-L)+10*E
    assert max(cos(w-2*P*j/k)for k in range(1,d) for j in range(k))+E<r
    assert cos(P/H)-E>Q(b,10000)
    y=[1000]
    for j in range(d):y.append(y[-1]*(r if j+1<d else Q(b,10000))//1)
    if d==7:assert all(a>=l for a,l in zip(y,[1000,976,952,928,904,780,780,780]))
    print('PASS',d,H,y)
