"""Two exact diagonals and a shortest path for order 16 at (4,13)."""
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache
assert __debug__
P=Q(3141592653589793,10**15)
B=7*P/16
ERR=Q(1,10**13)
F=10**11

def floor(x):
    return int(x//1)
def ceil(x):
    return -floor(-x)
@lru_cache(None)
def cosq(x):
    assert abs(x)<4
    return Q(floor(10**14*sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(16))),10**14)
def sinq(x):
    assert abs(x)<1
    return sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(9))

@lru_cache(None)
def cycle(n):
    return tuple(range(0,n,2))+tuple(reversed(range(1,n,2)))
@lru_cache(None)
def phase(T):
    # For 0<=T<=16*1.38 the nearest period lies in the displayed set.
    assert 0<T<33
    return min(abs(T-2*j*P) for j in range(7))
# Positive definiteness of diag(d/F) minus the Hermitian cyclic score.
def positive(d,T):
    n=len(d)
    R=ceil(F*(cosq(phase(T))+ERR))
    if n==1:return d[0]>R
    a=[2*int(d[k]) for k in cycle(n)]
    x,y=0,1
    for k,v in enumerate(a):
        x,y=y,v*y-F*F*x
        if k+1<n and y<=0:return False
    s,t=0,1
    for v in a[1:-1]:
        s,t=t,v*t-F*F*s
    return y-F*F*t-2*R*F**(n-1)>0

L=[1000,988,977,966,954,944,933,922,911,826,826,826,826,780,627,527]
X=[Q(i,1000)**2 for i in L]
diags={6:[236,528,772,420,0,0],11:[160,51,169,153,0,0,111,149,0,0,0]}
c=cosq(P/16)-ERR
dp=[Q(0)]
for j in range(1,17):
    cost=[]
    for i in range(j):
        k=j-i
        v=c-cosq(phase(B*k)/k)-ERR
        if k%4==0:
            assert phase(B*k)==k*P/16
            v=Q(0)
        lower=v*(sum(X[i:j]) if v>=0 else k)
        if k in diags:
            w=[Q(a,10000) for a in diags[k]]
            assert len(w)==k and min(w)>=0
            assert positive([floor(F*(c-a)) for a in w],B*k)
            lower=max(lower,sum(a*x for a,x in zip(w,X[i:j])))
        cost.append(dp[i]+lower)
    dp.append(min(cost))
print([float(t) for t in dp])
assert dp[-1]>=0
print("PASS")
