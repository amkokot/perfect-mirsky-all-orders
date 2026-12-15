"""Crossings of the union of polygons through order 21. Rational arithmetic only."""
from fractions import Fraction as Q
from math import factorial
lo=Q(3141592653589,10**12)
hi=Q(3141592653590,10**12)

def atan_sum(d,n):
    return sum(Q((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(n))

def cos(x,n):
    assert 0<=x<=hi/3
    return sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(n))

def radius(k,left,right):
    a=left*k
    b=right*k
    j=a//1
    assert j<=a<=b<j+1
    center=j+Q(1,2)
    mn=max(0,center-b,a-center)
    mx=max(abs(a-center),abs(b-center))
    lower=cos(hi/k,10)/cos(2*lo*mn/k,11)
    upper=cos(lo/k,11)/cos(2*hi*mx/k,10)
    return lower,upper

def verify(n,d,e,p,r):
    assert 16*atan_sum(5,12)-4*atan_sum(239,13)>lo
    assert 16*atan_sum(5,13)-4*atan_sum(239,12)<hi
    a,b=[(p+Q(x,e*100000))/d for x in (r,r+1)]
    assert (p*e+1)%d==0
    assert radius(d,a,a)[0]>radius(e,a,a)[1]
    assert radius(d,b,b)[1]<radius(e,b,b)[0]
    lower=min(radius(k,a,b)[0] for k in (d,e))
    other,k=max((radius(k,a,b)[1],k) for k in range(3,n+1) if k not in (d,e))
    assert lower>other
    print(d,e,p,r,k,((lower-other)*10**6)//1)

if __name__=='__main__':
    verify(21,11,13,5,45247)
    verify(21,11,14,7,43203)
    verify(21,11,15,8,41339)
