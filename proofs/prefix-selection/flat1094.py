"""Vertex check of a flat initial segment of the row factors. Assertions required."""
import os
for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):os.environ[name]="1"
from math import factorial
from math import pi
import numpy as np
from functools import lru_cache
from fractions import Fraction as Q
import json
assert __debug__
P=Q(3141592653589793,10**15)
B=P/8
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
    assert abs(x)<1.4
    return sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(9))

@lru_cache(None)
def cycle(n):
    return tuple(range(0,n,2))+tuple(reversed(range(1,n,2)))
@lru_cache(None)
def phase(T):
    # For 0<=T<=14*pi the nearest period lies in the displayed set.
    assert 0<T<48
    return min(abs(T-2*j*P) for j in range(9))

M=10**6
def vertices(L,U):
    n=len(L)
    assert n==len(U)==13 and L[0]==1000 and all(0<=l<=u<=1000 for l,u in zip(L,U))
    assert all(x[i]>=x[i+1]for x in (L,U)for i in range(n-1))
    def visit(prev,r):
        i=len(r)
        if i==n:
            yield tuple(r)
        for j in range(i,n):
            if L[i]>U[j]:break
            for v in sorted(set([L[i],U[j]])):
                if v<prev:yield from visit(v,r+[v]*(j-i+1))
    return list(visit(2000,[]))
def arms(i,j,h):
    lo=max(h-1,i)
    if lo>=j-1:
        yield tuple(range(i,j))
        return
    for mask in range(1<<(j-lo-2)):
        p=[lo]+[t for t in range(lo+1,j-1) if mask>>(t-lo-1)&1]+[j-1]+[t for t in range(j-2,lo,-1)if not mask>>(t-lo-1)&1]
        q=list(range(i,j))
        for k,r in enumerate(p):q[r-i]=p[k-1]
        yield tuple(q)
def det(d,w,R):
    assert all(type(v)==int for v in d+w+[R])
    x,y=0,1
    for k,v in enumerate(d):
        x,y=y,v*y-w[k-1]**2*x
        if k+1<len(d)and y<=0:return False
    s,t=0,1
    for k,v in enumerate(d[1:-1],1):
        s,t=t,v*t-w[k-1]**2*s
    from math import prod
    return F*(y-w[-1]**2*t)-2*R*prod(w)>0
def upper(allw,T):
    # Return integer upper score in units 1/(1000 M).
    R=ceil(F*(cosq(phase(T))+ERR))
    out={}
    work=[]
    for w in set(allw):
        if len(w)==1:out[w]=-((-R*w[0])//F)
        elif not w[0]:out[w]=sum(w)
        else:work.append(w)
    if work:
        W=np.array(work,dtype=float)
        V=W[:,0:1]/W
        V[:,0]=0
        l=np.zeros((len(work),1));r=l+pi
        for _ in range(36):
            mid=(l+r)/2
            y=mid+np.arcsin(V*np.sin(mid)).sum(1,keepdims=True)
            test=y<float(phase(T))
            l=np.where(test,mid,l);r=np.where(test,r,mid)
        score=np.sqrt(np.maximum(0,1-(V*np.sin(mid))**2))*W
        score[:,0]=W[:,0]*np.cos(mid[:,0])
        ds=np.rint(score+np.roll(score,1,axis=1)).astype(int).tolist()
        for w,d in zip(work,ds):
            out[w]=sum(w)
            for e in [3,20,200,2000,20000,200000]:
                diag=[v+e for v in d]
                if det(diag,list(w),R):
                    out[w]=min(out[w],(sum(diag)+1)//2)
                    break
    return out
def check(L,U,h,y):
    # Specific to (3,11) at 13
    n=13
    assert all(type(v)==int for v in L+U+[h])
    assert 1<=h<n and len(y)==2*n-h+2 and all(type(v)==int for v in y)
    b=[M]*h+y[n:-2];w,u=y[-2:]
    assert b[-1]>0 and min(w,u)>=0 and all(p>=q for p,q in zip(b,b[1:]))
    B=(Q(7,11)+Q(9,12))*P/2
    D=B-7*P/11
    C,S=Q(978249,M),Q(18115,M)
    for t,k in [(-D,11),(D,12)]:
        assert cosq(P/k)-ERR>C*(cosq(t)+ERR)+S*sinq(t)+ERR
    ang=[Q(t,M)for t in y[:n]]
    assert min(ang)>=Q(-11,10) and max(ang)<=Q(4,5)
    def rates(t):
        R=cosq(P/12)-ERR
        return (C*(cosq(t)-ERR)+S*sinq(t)-ERR,
          (cosq(P/11)-ERR)*(cosq(t+D)-ERR)+Q(286,1000)*(sinq(t+D)-ERR),
          R*(cosq(D-t)-ERR)+Q(262,1000)*(sinq(D-t)-ERR))
    target=[tuple(floor(F*t) for t in rates(a)) for a in ang]
    c=floor(F*(cosq(P/12)-ERR))
    d=ceil(F*(cosq(9*P/12)+ERR))
    def toll(i,x):
        r,s=x[-2:]
        if i==n-1:return -w*182*s*F//100+u*(c-d)*s
        if i==n-2:return w*F*(r-s)+u*(c*s-F*r)
        return -w*F*(s+x[i])+u*(c*s-F*x[i])
    X=vertices(L,U)
    assert X
    dp=[[0]*len(X)]
    for j in range(1,n+1):
        best=[-10**40]*len(X)
        for i in range(j):
            T=sum(ang[i:j])+(j-i)*B
            for q in arms(i,j,h):
                cols=[tuple(sorted(b[t]*x[k] for k,t in enumerate(q,i))) for x in X]
                vals=upper(cols,T)
                for k,v in enumerate(cols):
                    best[k]=max(best[k],dp[i][k]+vals[v]*F-(toll(i,X[k])if j==n else 0))
        dp.append(best)
    diff=min(min(sum(target[k][g]*b[k]*x[k]for k in range(n)) for g in range(3))-v for x,v in zip(X,dp[-1]))
    assert diff>0,diff
    return len(X),diff
if __name__=="__main__":
    import sys
    records=json.load(open(sys.argv[1]))
    assert len(records)==4
    for data,l,u in zip(records,[0,120,185,235],[120,185,235,285]):
        assert data[0]==[1000]+[910]*4+[827]*4+[710]*2+[235,l]
        assert data[1]==[1000]*10+[760,285,u]
        print("PASS",*check(*data))
