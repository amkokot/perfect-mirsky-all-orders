"""An order-16 prefix certificate with prices in two groups."""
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
b=P/16
floors=[1000,990,980,970,960,950,940,930,920,910,900,850]+[714,630,600,560]
assert m.sinq(b-2*P*Q(484,1024)/60)+err<Q('.147')
assert (m.cosq(b)-err)*(m.sinq(b-2*P*Q(550,1024)/60)-err)>Q('.136')
@lru_cache(None)
def target(y):
    tilt=Q(y,1000)
    return m.floor(F*((m.cosq(b)-err)*(m.cosq(tilt)-err)-Q(147 if y>0 else 136,1000)*(m.sinq(tilt)+err)))
@lru_cache(None)
def rule(l,x):
    T=l*9*b+Q(x,1000)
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
def prove(L,U,y,z,tail=140):
    r=(target(y),)*13+(target(z),)*3
    a=L[-1]
    L=tuple(x*x for x in L); U=tuple(x*x for x in U)
    if sum((F-c)*x for c,x in zip(r,U))>a*max(400,a-tail)*F:return False
    dp=[0]
    for j in range(1,17):
        best=10**30
        for i in range(j):
            l=j-i
            left=max(0,min(j,13)-i)
            x=left*y+(l-left)*z
            v,C=rule(l,x)
            value=sum((c-C)*(a if c>=C else u) for c,a,u in zip(r[i:j],L[i:j],U[i:j]))
            if y==z==0 and l%4==0:value=max(value,0)
            if l>=3 and dp[i]+value<min(best,0):
                value=max(value,better(L[i:j],U[i:j],r[i:j],v))
            best=min(best,dp[i]+value)
        dp.append(best)
    return best>=0
def check(a,A,c,C,tail=140):
    L=floors[:]
    U=[1000]*16
    L[12]=max(L[12],a);U[12]=A
    L[15]=max(L[15],c);U[15]=C
    for i,g in [(12,120),(13,135),(14,40)]:
        L[i+1]=max(L[i+1],L[i]-g)
    for i in range(14,-1,-1):L[i]=max(L[i],L[i+1])
    for i,g in [(14,40),(13,135),(12,120),(11,136)]:U[i]=min(U[i],U[i+1]+g)
    for i in range(1,16):U[i]=min(U[i],U[i-1])
    if any(x>y for x,y in zip(L,U)):return 0
    for y,z in [(0,0),(-9,25),(-12,45),(-6,16),(-3,9),(-1,3),(-14,42),(-19,60)]:
        if prove(L,U,y,z,tail):return 1
    if max(A-a,C-c)<=2:
        print('miss',a,A,c,C,L[-4:],U[-5:],flush=True)
        raise AssertionError((a,A,c,C))
    if A-a>=C-c:
        v=(a+A)//2
        return check(a,v,c,C,tail)+check(v,A,c,C,tail)
    v=(c+C)//2
    return check(a,A,c,v,tail)+check(a,A,v,C,tail)

if __name__=="__main__":
    print('low',check(714,1000,560,620,55),flush=True)
    print('top',check(714,1000,620,1000,140),flush=True)
