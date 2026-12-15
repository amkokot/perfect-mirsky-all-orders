"""Exact controls for UNIFORM-RADIAL-REPAIR. Python standard library."""
from fractions import Fraction as Q
from math import factorial
assert __debug__
P=Q(3141592653589793,10**15)
U=P+Q(1,10**15)
def exp_hi(x):
    assert 0<=x<6
    return sum(x**j/factorial(j) for j in range(31))+x**31/factorial(31)/(1-x/32)
def cos_lo(x):
    assert 0<=x<=2
    return sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(10))
def sin_hi(x):
    assert 0<=x<=2
    return sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(9))
t=4*U/3
assert 2*exp_hi(t)<132
for m,k in [(6,30),(8,14),(10,9),(12,7),(16,5),(20,4)]:
    b=U/m
    c=cos_lo(b)
    assert c>0 and 2*exp_hi(t*sin_hi(b)/c)<k*c*c
r=Q(9782,10000)
D=(Q(9,12)-Q(7,11))*P/2
assert cos_lo(U/11)+cos_lo(U/12)>2*r*(1-D**2/2+D**4/24)
assert Q(252,100)*cos_lo(4*U/11)*r**2>1
print('PASS uniform 132, even thresholds and local 2.52')
