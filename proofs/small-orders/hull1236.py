"""Small rational check for eleven vertices and ordered radius floors."""
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache
assert __debug__
P=Q(3141592653589793,10**15)
e=Q(1,10**12)
@lru_cache(None)
def c(x):
    assert abs(x)<2
    return sum((-1)**i*x**(2*i)/factorial(2*i)for i in range(12))
def s(x):return c(P/2-x)
def R(x):return (c(P/12-x/3)+e)/(c(P/12)-e)
def L(x):return (c(P/33+x/3)+e)/(c(P/11)-e)
q=Q(379,1000)
r=Q(9784,10000)
d=Q(3055,10000)
assert c(P/11)-e>Q(95,100) and c(2*P/11)-e>Q(84,100)
assert max(R(d),L(d))*r<1
for x,w,b in [(d,q,max(R(d),L(d))),(2*P/11,q,L(2*P/11)),(Q(15,100),Q(323,1000),R(Q(15,100)))]:
    assert b**3<c(x)+w*s(x)-2*e
assert s(P/10)-e>Q(323,1000)*(c(P/10)+e)
def B(x):return (2*P-8*x)/9
def passes(a,b):
    v=max(r,1/R(b),1/L(a))
    # v^(8/3) >= v^2 (1 - 2/3 (1-v) - (1-v)^2)
    u=1-v
    assert 0<=u<Q(22,1000)
    t=v**2*(1-Q(2,3)*u-u*u)
    assert t**3<=v**8
    return t*(s(a)-e)+v**3*(s(B(b))-e)>s(b+B(b))+e
def visit(a,b,n=0):
    if passes(a,b):return 1
    assert n<12
    h=(a+b)/2
    return visit(a,h,n+1)+visit(h,b,n+1)
print("stochastic leaves",visit(Q(15,100),2*P/11))
for k,rate in [(13,710),(10,765),(9,782),(8,800)]:
    assert r**12>Q(rate,1000)**6*(1+q*q)**k
    assert r*r*(c(2*P/11)-e)>Q(rate,1000)
print("PASS")
assert r**5*(c(P/11)-e)>Q(847,1000)
assert r**4>Q(801,1000)*(1+q*q)
assert r**8>Q(847,1000)**2*(1+q*q)
assert 1+q*q>1/r**4
print("PASS predecessor hypotheses")
