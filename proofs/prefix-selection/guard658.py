"""Exact costs and competing assignments at (3,13), n=15."""
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache
from itertools import combinations
assert __debug__
P=Q(3141592653589793,10**15)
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



from itertools import product
B=3*P/5
c=cosq(P/15)-ERR
C=cosq(P/11)-ERR
b=7*P/11
a=9*P/13
def cs(x):return cosq(phase(abs(x)+2*P)) # inputs restricted below
def sn(x):return cosq(P/2-x)
# positive linear combination of the two normals
assert 11*((c*(sn(a-b)-ERR)+(cosq(P/13)-ERR)*(sn(b-B)-ERR))/(sn(a-B)+ERR)-C-2*ERR)>Q(28,100)
assert C>Q(95949,100000)
v=[0,1287164,669130,0,27091,169130,0,-17827,27091,0,-21853,-7207,0,-20685,-17827,0]
for k in range(1,16):
    if phase(B*k)==k*P/15:assert v[k]==0
    else:assert c-cosq(phase(B*k)/k)-ERR>=Q(v[k],10**6)
W={4:[1007,0,0,0],8:[300,461,297,417,522,0,0,0]}
for k,w in W.items():
    assert positive([floor(F*(c-Q(t,10000))) for t in w],k*B),k
L=[1000,984,968,952,936,920,904,888,872,856,750,750,450,450,450]
X=[i*i for i in L]
def deficit(i,k):
    z=v[k]*(k*10**6 if v[k]<0 else sum(X[i:i+k]))
    if i+k==15 and k in W:
        z=max(z,100*sum(x*y for x,y in zip(X[i:],W[k])))
    return z
def parts(n):
    if n==0:yield ()
    for k in range(1,n+1):
        for p in parts(n-k):yield (k,)+p
bad=[p for p in parts(15) if sum(deficit(sum(p[:i]),k) for i,k in enumerate(p))<0]
print(bad)
assert bad==[(11,4)]
# Actual cycles may use arbitrary subsets inside each of these blocks.
def lower(p,x):
    return sum(k*v[k]*(10**6 if v[k]<0 else x*x) for k in p)
assert all(lower(p,750)+sum(v[k]*(sum(X[11-k:11])-k*750**2) for k in p if v[k]>0)+100*1007*750**2>=0 for p in parts(11) if p!=(11,))
assert all(lower(p,450)+lower([11],750)>=0 for p in parts(4) if p!=(4,))
A=Q(7927,100000); h=Q(2709,100000); H=h+Q(642,1000)
assert 11*(cs(B-6*P/11)+ERR-c)<A
assert c-cosq(P-B)-ERR>H and c-cosq(B-P/2)-ERR>h
gamma=[c-cs(B-6*P*(k+1)/11)-ERR for k in range(1,11)]
assert min(gamma)>0
def dual(m):return Q(m*m,4)/h+(m-Q(m*m,4))/H
assert (A-Q(9,16)/dual(1))*sum(1/g for g in gamma)/11<Q(26,100)**2
for i in range(1,6):
    assert C-cosq((2*i+1)*P/11)-ERR-Q(52,100)*(sn(i*P/11)+ERR)>Q(15,100)
M=10**8
@lru_cache(None)
def kernel(d,t):
    y=Q(0)
    for k,g in enumerate(gamma,1):
        x=cosq(((t-2*k*d+11)%22-11)*P/11)+ERR
        y+=x/(g if x>=0 else g+4*ERR)
    return ceil(y*M/11)
table={}
for first in [0,None]:
    for l in product([-1,1,0] if first==0 else [-1,1],repeat=10 if first==0 else 11):
        word=(0,)+l if first==0 else l
        m=word.count(0)
        if m>4:continue
        b=sum(x==-1 and word[j-1]==1 for j,x in enumerate(word))
        ids=[j for j,x in enumerate(word) if x]
        norm=sum(kernel(i-j,word[i]-word[j]) for i in ids for j in ids)
        table[m,b]=max(table.get((m,b),0),norm)
for (m,b),val in sorted(table.items()):
    assert A*(Q(val,M)+dual(m))<Q(28000+15000*b+95949*m,100000)**2
print("PASS",sorted(table.items()))
