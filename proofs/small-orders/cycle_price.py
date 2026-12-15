"""Two directions suffice under the stated radius conditions at order 21."""
from fractions import Fraction as Q
from math import factorial, isqrt
from functools import lru_cache

assert __debug__
P=Q(3141592653589793,10**15)
err=Q(1,10**13)
scale=10**14
b=P/21
z=Q(7,10)**2
m=Q(89,100)**2
slope=Q(96,1000)

@lru_cache(None)
def cos(x):
    assert abs(x)<4
    v=sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(16))
    return Q(v*scale//1,scale)

def sin(x):
    assert abs(x)<1
    v=sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(9))
    return Q(v*scale//1,scale)

def support(n,T):
    # The nearest multiple of 2 pi to total T is among 0 through 3.
    a=min(abs(T-2*k*P) for k in range(4))/n
    return cos(a)+err

def best(n,T):
    return max((support(k,k*T) for k in range(1,n+1)),default=Q(0))

def target(y):
    return (cos(b)-err)*(cos(y)-err)+slope*(sin(y)-err)

def check(lo,hi,shift):
    lo,hi,y=(Q(t,1000) for t in (lo,hi,shift))
    w=-y*11/10
    assert 11*(sin(y)-err)+10*hi*(sin(w)-err)>0 or not y
    Y=3*b+y
    Z=3*b+w
    G,H=target(y),target(w)
    worst=Q(1)
    for i in range(12):
        B=best(i,Y)
        for j in range(12,22):
            if i==0 and j==21 and not y:
                continue
            k=21-j
            C=support(j-i,(11-i)*Y+(j-11)*Z)
            D=best(k,Z)
            # Kinks of the two rank-sum restrictions.
            points={lo,hi,(z*k+j-11)/10}
            if i<11:
                points.add((11-i/m)/(11-i))
            bonus=0
            if j==21 and i in (10,11) and hi<=Q('.80'):
                n=j-i
                T=(11-i)*Y+10*Z
                cs=sorted([cos(abs((T-2*l*P+n*P)%(2*n*P)-n*P)/n)
                           for l in range(n)],reverse=True)
                denom=sum(1/(cs[0]-v-2*err) for v in cs[1:])
                assert cs[0]>cs[1]+2*err
                bonus=n/denom
                for t in range(int(lo*1000),int(hi*1000)+1):
                    points.add(Q(t,1000))
            for x in points:
                if not lo<=x<=hi:
                    continue
                left=min(i/m,11-(11-i)*x)
                right=max(k*z,10*x-(j-11))
                assert i<=left and right<=k*x
                value=11*(G-C)+10*x*(H-C)
                value+=min(i*(C-B),left*(C-B))
                value+=min(k*x*(C-D),right*(C-D))
                if bonus:
                    upper=min(hi,x+Q(1,1000))
                    a=(10*upper+(11-i)*m)/(21-i)
                    upperroot=Q(1+isqrt(a.numerator*10**20//a.denominator),10**10)
                    value+=bonus*max(0,Q('.89')-upperroot)**2
                assert value>0,(i,j,x,float(value))
                worst=min(worst,value)
    print(lo,hi,shift,int(worst*10**9))

if __name__=="__main__":
    d=2*P*(Q(1,11)-Q(520,1024*132))-3*b-err
    assert 0<d<Q(1,8) and (cos(b)-err)*(sin(d)-err)>slope
    a=490
    for b0,y in [(705,30),(760,20),(800,15),(850,10),(1000,0)]:
        check(a,b0,y)
        a=b0
