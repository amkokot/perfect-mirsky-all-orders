"""Two negative-side constraints at n=15. Run with assertions."""
from fractions import Fraction as Q
from math import factorial
assert __debug__
P=Q(3141592653589,10**12)
def cosq(a):
    assert 0<=a<=P
    return sum((-1)**i*a**(2*i)/factorial(2*i) for i in range(16))
# Error from pi times a multiplier <=1 is at most 1e-12.
# The tail is below 4^32/32! < 1e-15.
D=Q(2,10**12)
assert Q(4**32,factorial(32))<Q(1,10**15)
c=cosq(P/15)-D
assert c>Q(978,1000)
for j,b in zip(range(1,15,2),[154657,548427,1292043,2265122,3409556,4685680,6065241]):
    assert (c-cosq(P/j)-D)*Q(b,10**6)>(15-j)*(1-c)
c=cosq(P/14)-D
assert 14*(1-c)<Q(3511,10000)
for j,mass in [(1,Q(36,100)),(3,Q(108,100)),(5,Q(2813,1000))]:
    assert mass*(c-cosq(P/j-P/14)-D)>(14-j)*(cosq(P/(14-j)-P/14)+D-c)
print("PASS odd tails and the even prefix")
