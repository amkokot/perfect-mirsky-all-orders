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

def check(L,U,y):
    # Frozen order 13, chamber (3,11)
    assert len(y)==17 and all(type(v)==int for v in L+U+y)
    X=vertices(L,U)
    assert X
    b=[M]*11+y[13:15]
    w,u=y[-2:]
    assert M>=b[-2]>=b[-1]>0 and min(w,u)>=0
    B=(Q(7,11)+Q(9,12))*P/2
    D=B-7*P/11
    C,S=Q(978249,M),Q(18115,M)
    for t,k in [(-D,11),(D,12)]:
        assert cosq(P/k)-ERR>C*(cosq(t)+ERR)+S*sinq(t)+ERR
    assert (cosq(D)+ERR)-(cosq(P/11)-ERR)<Q(139,1000)*(sinq(D)-ERR)
    assert (cosq(D)+ERR)-(cosq(P/12)-ERR)<Q(103,1000)*(sinq(D)-ERR)
    ang=[Q(t,M)for t in y[:13]]
    assert max(map(abs,ang))<=Q(314,100)
    psi=[B+t for t in ang]
    assert all(0<t<4 for t in psi)
    def rates(t):
        s=sum((-1)**i*t**(2*i+1)/factorial(2*i+1) for i in range(16))
        return [floor(F*(a*(cosq(t)-ERR)+d*s-ERR))for a,d in [(C,S),(1,Q(139,1000)),(1,-Q(103,1000))]]
    target=[rates(t) for t in ang]
    c=floor(F*(cosq(P/12)-ERR))
    d=ceil(F*(cosq(9*P/12)+ERR))
    A,Z=11,12
    best=[-10**40]*len(X)
    for path in [[],[(A,A)],[(Z,Z)],[(A,Z)],[(Z,A)],[(A,A),(Z,Z)],[(A,Z),(Z,A)]]:
        active=[i for i in (A,Z) if i not in dict(path)]
        free=[j for j in (A,Z) if all(j!=k for i,k in path)]
        pairs=list(zip(list(range(11-len(active)))+active,range(11)))
        pairs+=list(zip(range(11-len(free),11),free))
        # A single non-loop edge stays in the global turn.
        attach=len(path)==1 and path[0][0]!=path[0][1]
        if attach:pairs+=path
        T=sum(psi[i]for i,j in pairs)
        cols=[tuple(sorted(b[i]*x[j]for i,j in pairs))for x in X]
        vals=upper(cols,T)
        swapped=(A,Z)in path and (Z,A)in path
        if swapped:
            other=[tuple(sorted([b[A]*x[Z],b[Z]*x[A]]))for x in X]
            extra=upper(other,psi[A]+psi[Z])
        loops=[(i,ceil(F*(cosq(psi[i])+ERR)))for i,j in path if i==j]
        for k,x in enumerate(X):
            score=F*vals[cols[k]]+sum(r*b[i]*x[i]for i,r in loops)
            if swapped:score+=F*extra[other[k]]
            r,s=x[A:]
            if (Z,Z)in path:toll=-w*182*s*F//100+u*(c-d)*s
            elif (Z,A)in path:toll=w*F*(r-s)+u*(c*s-F*r)
            else:toll=-w*F*(s+1000)+u*(c*s-F*1000)
            best[k]=max(best[k],score-toll)
    diff=min(min(sum(target[k][g]*b[k]*x[k]for k in range(13)) for g in range(3))-v for x,v in zip(X,best))
    assert diff>0,diff
    return len(X),diff

if __name__=="__main__":
    import sys
    records=json.load(open(sys.argv[1]))
    endpoints=[0,58,80,105,130,170,300]
    assert len(records)==len(endpoints)-1
    for data,l,u in zip(records,endpoints,endpoints[1:]):
        assert data[0]==[1000]+[910]*4+[827]*4+[710]*2+[285,l]
        assert data[1]==[1000]*10+[790,300,u]
        print("PASS",*check(*data))
