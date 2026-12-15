"""An full-height order-17 certificate with prices in two groups."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import pair74 as m
from scipy.optimize import minimize
import numpy as np
from functools import lru_cache
from fractions import Fraction as Q
assert __debug__
P,F,err=m.P,m.F,m.ERR
b=P/17
floors=[1000,988,977,961,950,940,927,916,906,894,884,874,765,765]
from price81 import guard
guard(17,5,floors,700,'.78','.86',Q(458,1024),Q(549,1024),Q(1,6),Q(1,3),0)
assert m.sinq(P*(1+2*Q(549,1024))/51)+err<Q('.128')
assert (m.cosq(b)-err)*(m.sinq(P*(1+2*Q(458,1024))/51)-err)>Q('.113')
@lru_cache(None)
def target(y):
    tilt=Q(y,1000)
    return m.floor(F*((m.cosq(b)-err)*(m.cosq(tilt)-err)+Q(113 if y>0 else 128,1000)*(m.sinq(tilt)-err)))
@lru_cache(None)
def rule(l,x):
    T=l*11*b+Q(x,1000)
    a=min(abs(T-2*k*P) for k in range(7))
    return a,m.ceil(F*(m.cosq(a/l)+err))
@lru_cache(12000)
def better(L,U,r,v):
    bounds=[(x/1e6,y/1e6) for x,y in zip(L,U)]
    def obj(x):
        d=np.asarray(m.propose(x,v))
        q=(np.asarray(r)-d)/F
        return q@x,q
    X=[a for a,_ in bounds]
    if any(a<b for a,b in bounds):
        X=minimize(obj,X,jac=True,bounds=bounds,method='L-BFGS-B',tol=1e-10).x
    d=m.propose(np.array(X),v)
    assert m.positive(d,v)
    return sum((a-c)*(x if a>=c else y) for a,c,x,y in zip(r,d,L,U))
def prove(L,U,y,z,tail=None):
    r=(target(y),)*15+(target(z),)*2
    a=L[-1]
    L=tuple(x*x for x in L); U=tuple(x*x for x in U)
    dp=[0]
    for j in range(1,18):
        best=10**30
        for i in range(j):
            l=j-i
            left=max(0,min(j,15)-i)
            x=left*y+(l-left)*z
            v,C=rule(l,x)
            value=sum((c-C)*(a if c>=C else u) for c,a,u in zip(r[i:j],L[i:j],U[i:j]))
            if y==z==0 and l==17:value=max(value,0)
            if l>=3 and dp[i]+value<min(best,0):
                value=max(value,better(L[i:j],U[i:j],r[i:j],v))
            best=min(best,dp[i]+value)
        dp.append(best)
    return best>=0

for a in range(450,700,50):
    assert prove(floors+[a]*3,[1000]*16+[a+50],10,-65),a
print("PASS")
