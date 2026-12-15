"""Rational controls for section 4 of REVERSE-RESIDUAL."""
from fractions import Fraction as Q
from math import factorial
assert __debug__
P=Q(3141592653589793,10**15)
def cos(a):
    assert 0<=a<=1
    return sum((-1)**i*a**(2*i)/factorial(2*i)for i in range(10))
e=Q(1,10**13)
assert 1/Q(factorial(20))+Q(1,10**15)<e
r=Q(9782,10000)
c=Q(9914,10000)
d=(Q(9,12)-Q(7,11))*P/2
assert cos(P/11)+cos(P/12)-2*e>2*r*(cos(d)+e)
assert cos(P/24)-e>c
assert (1-r)**2+(2*Q(31416,10000)/33)**2<Q(193,1000)**2
assert Q(94,1000)*Q(193,1000)<Q(182,10000)
assert Q(6,10)*(1-r*c)==Q(18127512,10**9)<Q(182,10000)
print('PASS')
