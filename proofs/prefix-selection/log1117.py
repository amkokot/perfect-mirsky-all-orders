"""Rational check of the constants in the log-return proof."""
from fractions import Fraction as Q
from math import factorial
assert __debug__
P=Q(3141592653589793,10**15)
E=Q(1,10**13)
def cos(x):
    assert abs(x)<1
    return sum((-1)**i*x**(2*i)/factorial(2*i)for i in range(10))
def sin(x):
    assert abs(x)<1
    return sum((-1)**i*x**(2*i+1)/factorial(2*i+1)for i in range(10))
def exp(x):
    assert abs(x)<Q('.1')
    return sum(x**i/factorial(i) for i in range(11))
def tan(x):
    assert 0<x<Q('.5')
    return sin(x)/cos(x)
p=Q('.4067')
w=Q('.4846')
u=Q('.451252')
r=Q('.981')
assert (1/r**2-cos(2*p)+E)<w*(sin(2*p)-E)
assert ((tan(P/7)+E)**2/(tan(p)-E)+tan(p)+E)/2<w
assert (tan(P/9)-E)**2>(1-r*r)/(1+r*r)
assert sin(u)-E>w*(cos(u)+E)
H=Q('.01919')
D=Q('.07')
assert exp(-H)+E<r and exp(-D)-E>Q('.932')
K=2*(D-H)
for row in [
    [(3,-K/3,373911),(4,K/4,500534)],
    [(4,-K/4,394846),(2,(D-2*H)/2,482613),(1,D,575240)],
    [(5,-K/5,406836),(2,K/2,544631)]]:
    assert sum(k for k,t,a in row)==7 and sum(k*t for k,t,a in row)==0
    for k,t,a in row:
        assert (cos(u)-E)*(exp(-t)-E)>cos(Q(a,10**6))+E
    assert 7*u+sum(k*Q(a,10**6)for k,t,a in row)<2*P
print("PASS log-return")
