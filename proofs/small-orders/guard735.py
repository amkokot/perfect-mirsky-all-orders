"""Two exact implications for PM. Run with assertions and fractions."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
assert __debug__
P=Q(3141592653589793,10**15)
err=Q(1,10**13)
def cos(x):
    assert abs(x)<1
    return sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(10))
def sin(x):
    assert abs(x)<1
    return sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(10))
# n=13. The upper endpoint of the reversed angular distance
# gives the lower chord radius on this interval.
left,right=Q(370,1024),Q(371,1024)
delta=2*P*(1-left)/91
r=Q(9902,10000)
assert cos(P/13)-err>r*(cos(P/13-delta)+err)
A0=2*P*(1-6*right/13)/7
A1=2*P*(1-6*left/13)/7
B0=2*P*left/13
B1=2*P*right/13
# A+B<1. Cubic-sine loss of the older test is not used.
gap=4*(sin(A0/2)-err)*(sin(B0/2)-err)*(sin((A0+B0)/2)-err)
cost=(1-r**7)*(sin(A1)+err)+(1-r**6)*(sin(B1)+err)
assert gap-cost>Q(1,1000)
print("PASS orders of the stochastic hull through 11 at (7,13), [370,371]/1024")
# n=15. The intersection with the left normal supplies the upper
# ordinate since its shifted sine is negative.
D=3*P/15
for x,b,y in [(P/8-D,P/8,116695),(P/3-D,P/9,113366)]:
    assert cos(b)-err>(cos(P/15)+err)*(cos(x)+err)+Q(y,10**6)*(sin(x)+err)
assert P/8<D-Q(235,1000) and D+Q(418,1000)<P/3
print("PASS projection targets at (8,9), order 15")
