"""Rational bounds for the Farey diagonal sum, independent of order."""
from fractions import Fraction as Q
from math import floor,ceil,isqrt
assert __debug__
J=Q('1.065')
def root(x):return Q(isqrt(int(10**16*x)),10**8)
def check(a,b,m,n=100):
    r=min(m+1,b+1); p=max(Q('.95'),Q('.99')*m*a/(m+a))
    w=1/(a*(a+m)); W=Q('19.8')*w*(r*r-p*p)
    v=min(m,a*a)
    tail=Q('10.4')*(b+1)**3/(v*v*n)
    assert (n+1)*v>J*r*r
    total=Q(0)
    # Only the two neighbors of L/(1+q) can contribute.
    for L in range(1,n+1):
        for k in range(floor(L/(1+b)),ceil(L/(1+a))+1):
            j=L-k
            s=max(abs(j-k*a),abs(j-k*b))
            l=max(p,j-k*b,k*a-j)
            if l>=r or s<p or not j>=0:continue
            u=min(r,s)
            if k==0 and j>m:continue
            if j==0 and k>1:continue
            V=j*m+k*a*a
            score=Q('10.4')*u**3/V**2
            if J*u*u>=V:score=max(score,Q('11.8')/max(l,root(V/J)))
            total+=min(score,Q('11.8')/l)
    val=W+total+tail
    return val

# q between 1 and 2, then successive half units through 5
edges=[Q(t,5) for t in range(5,11)]+[Q(t,2) for t in range(5,11)]+list(map(Q,range(6,21)))
bounds=[(182,122),(142,116),(118,112),(99,112),(88,109),
        (104,80),(73,80),(77,68),(64,69),(68,60),(60,61)]+[(60,60)]*15
assert len(bounds)+1==len(edges)
def reduce_band(a,b,m,d,depth=0):
    if check(a,b,m)+Q(60,d)<Q('.415')*d:return 1
    assert depth<14,(m,a,b,d)
    mid=(a+b)/2
    return reduce_band(a,mid,m,d,depth+1)+reduce_band(mid,b,m,d,depth+1)

def audit():
    tests=0
    for a,b,limits in zip(edges,edges[1:],bounds):
        for j,d in enumerate(limits):
            m=floor(a)+j
            tests+=reduce_band(a,b,m,d)
            assert (d-1)*(m+1)<=365 or d==60
    # q >= 20
    a=Q('1.05')
    W=Q('19.8')*(a*a-(Q('.99')*19/39)**2)/Q('1.95')
    U=Q('13.4')*(Q(10,19)+a**4/4)
    V=Q('10.4')*Q('1.65')*a**3*Q('.625')/Q('1.95')**2
    assert W+U+V+1<Q('.415')*60
    print('PASS',tests,'rational intervals and the unbounded tail')
def covered(n,d,e):
    if d<60:return False
    q=Q(e,d)
    if q>=20:return True
    assert q.denominator!=1
    i=next(i for i,b in enumerate(edges[1:]) if q<=b)
    j=n//d-floor(q)
    assert j in (0,1)
    return d>=bounds[i][j]

def census():
    from math import gcd
    count=incidences=0
    for e in range(64,450):
        for d in range(60,e):
            if gcd(d,e)!=1:continue
            a=e
            while a<=min(d+e-1,449):
                n=min((a//d+1)*d-1,d+e-1,449)
                if covered(n,d,e):
                    count+=1
                    incidences+=n-a+1
                else:assert n<365
                a=n+1
    print(count,'intervals and',incidences,'incidences')
if __name__=='__main__':
    audit()
    census()
