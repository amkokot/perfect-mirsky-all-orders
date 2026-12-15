"""Exact lower bounds on simultaneous angular distortions, in radians squared."""
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache
from itertools import combinations
assert __debug__
P=Q(3141592653589793,10**15)
def rows(ids,m):
    k=len(ids)
    for i,v in enumerate(ids):
        yield (v,ids[(i+m)%k],Q(m,k)-int(i+m>=k))

def minimum(n,parts):
    # rank-one sum in the angles measured in turns and a constant
    A=[[Q(0)]*(n+1) for _ in range(n+1)]
    for block,price in parts:
        for i,j,c in block:
            for t,x in ((i,-1),(j,1),(n,-c)):
                for s,y in ((i,-1),(j,1),(n,-c)):
                    A[t][s]+=price*x*y
    for i in range(n):
        diag=A[i][i]
        if diag==0:
            assert not any(A[i][i:])
            continue
        assert diag>0
        for j in range(i+1,n+1):
            q=A[j][i]/diag
            if q:
                for k in range(i+1,n+1):
                    A[j][k]-=q*A[i][k]
    return A[-1][-1]*4*P**2
def prove(h,m,H,M,tests):
    for p,q,b in tests:
        values=[]
        for removed in combinations(range(1,H),H-h-1):
            ids=sorted(set(range(1,H))-set(removed))
            values.append(minimum(H,[(rows(ids,m),p),(rows(range(H),M),q)]))
        assert min(values)>=Q(b,1000)
        print(h,H,p,q,b,float(min(values)))
prove(12,4,14,5,[(1,1,234),(1,2,326),(1,5,425),(2,1,300),(5,1,361)])
prove(14,5,15,5,[(1,1,279),(1,2,372),(1,5,465),(2,1,373),(5,1,469)])


B=11*P/15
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
    # For 0<=T<=60 the nearest period lies in the displayed set.
    assert 0<T<60
    return min(abs(T-2*j*P) for j in range(11))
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



B=11*P/15
v=[0,1647278,309016,0,235002,0,0,52843,-20482,0,0,-21672,0,-15501,-20063,0]
c=cosq(P/15)-ERR
assert 1-c<Q(21853,10**6) and 15*(1-c)<Q(328,1000)
for k in range(1,16):
    if phase(B*k)==k*P/15:assert v[k]==0
    else:assert c-cosq(phase(B*k)/k)-ERR>=Q(v[k],10**6)
for w in [[181,181,134,134]+[0]*8+[1848],[176]*4+[12]*2+[0]*6+[1639],[171]*4+[77]*2+[0]*6+[1425],[167]*4+[142]*2+[0]*6+[1237],[163]*6+[58]*2+[0]*4+[1033]]:
    assert positive([floor(F*(c+Q(t,10000))) for t in w],13*B)
L=[1000,984,968,952,936,920,904,888,872,760,760,760]
X=[Q(i,1000)**2 for i in L+[580]*3]
D=[Q(0)]
for j in range(1,16):
    D.append(min(D[i]+v[j-i]*(j-i if v[j-i]<0 else sum(X[i:j])) for i in range(j)))
assert D[15]>=0
T=2*P*(Q(1,3)+Q(610,1024*42))
assert cosq(T)-ERR>-Q(58,100)
assert cosq(T-P/2)-ERR>Q(80,100)/Q(985,1000)
assert Q(985,1000)*(-cosq(2*T-2*P)-ERR)>Q(32,100)
assert Q(985,1000)**2-Q(2764,10000)**2/Q(297,100)>Q(97,100)**2
print("PASS exact constants")
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import price81 as w
w.guard(14,4,L,720,'.785','.88',Q(409,1024),Q(610,1024),Q(1,6),Q(1,3),394)
print("PASS prefix")
