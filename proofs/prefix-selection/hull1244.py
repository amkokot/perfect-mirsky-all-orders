"""Order 13 negative chamber. Rational constants and stochastic test."""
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
def tan(x):return (s(x)+e)/(c(x)-e)
def lower(x):return (s(x)-e)/(c(x)+e)
q=Q(328,1000);r=Q(9769,10000)
def R(x):return (c(P/12-x/2)+e)/(c(P/12)-e)
def L(x):return (c(x/2)+e)/(c(P/13)-e)
def right(x):return tan(P/12)+tan(x/2)/(2*(c(P/12)-e)**2)
def left(x):return (tan(x/2)+tan(P/13)**2/lower(x/2))/2
d=Q(2225,10000)
assert max(R(d),L(d))*r<1
assert max(right(d),left(d))<q
a=Q(20,100);b=Q(24,100)
assert max(right(a),left(b))<lower(P/10)
def B(x):return (2*P-9*x)/10
def visit(a,b,n=0):
    v=max(r,1/R(b),1/L(a))
    t=Q(1)-Q(9,5)*(1-v)
    assert t>0 and t**5<=v**9
    if t*(s(a)-e)+v**2*(s(B(b))-e)>s(b+B(b))+e:return 1
    assert n<12
    h=(a+b)/2
    return visit(a,h,n+1)+visit(h,b,n+1)
print("stochastic leaves",visit(a,b))
assert r**4>Q(710,1000)**4*(1+q*q)**11 and r*(c(2*P/13)-e)>Q(710,1000)
assert r**3*(c(P/13)-e)>Q(875,1000)
assert r**4>Q(861,1000)**2*(1+q*q)**2 and r**4>Q(875,1000)**2*(1+q*q)
assert 1+q*q>1/r**2
eta=Q(317,1000);f=Q(511,10000)
def exp(x,k):return sum(x**i/factorial(i) for i in range(k+1))
assert lower(eta)>q and exp(2*f,5)>1+q*q
z=(r-Q(4,5))/(r+Q(4,5))
D=4*(z+z**3/3)
assert D>f
@lru_cache(None)
def C(x):
    # cos(y)<exp(-x) proves y>C(x).
    assert 0<=x<1
    lo=0;hi=100000
    while hi-lo>1:
        m=(lo+hi)//2
        if c(Q(m,100000))+e<exp(-x,9):hi=m
        else:lo=m
    assert c(Q(hi,100000))+e<exp(-x,9)
    return Q(hi,100000)
for k in range(1,11):
    if k*f<D:continue
    rhs=11*eta+k*C(f-D/k)+(12-k)*C(((11-k)*f+D)/(12-k))
    assert rhs<2*P
    print('width slack',k,(2*P-rhs)*10**6//1)
print('PASS')
