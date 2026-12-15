"""Exact sufficient assignment tests for a pair of adjacent coprime strides."""
from fractions import Fraction as Q
from math import gcd, isqrt

assert __debug__
P, R = Q(3141592653589,10**12), Q(3141592653590,10**12)
def sqrt(x):
    return Q(1+isqrt(x*10**16//1),10**8)
def up(x):
    return Q(1+x*10**8//1,10**8)

def allowed(h,z):
    b=R/h
    s=b-b**3/6+b**5/120
    sl=P/h-b**3/6
    cap=Q('1.4')
    assert z*(cap**2/2-cap**4/24)>h*b*b/2
    for _ in range(5):
        J=Q(1,2)-(cap**2+2*b*cap+3*b*b)/24
        x=up(s*sqrt(Q(h))*(sqrt(1/z)-1)/J)
        cap=min(cap,b+x)
    D=x*sqrt(Q(h*h-1,12*h))
    H=up(((1-z)/2+D**2/6)*x*sqrt(Q(1,h))/(2*sl*z*(1-D**2/2)))
    W=up(D+H)
    assert W<Q('.36')
    low=z*(1-W**2/6)
    high=up((1+W**2*(1/z**2-1)/5)/z)
    while high*W-(high*W)**3/6 < (W-W**3/6+W**5/120)/z:
        high+=Q(1,1000)
    assert high*W<1
    # Global estimate covers every displacement t after end.
    end=0
    for t in range(1,(h-1)//2+1):
        a=(2*t+1)*P/h
        lhs=z*(1-b*b/2-(1-a*a/2+a**4/24-a**6/720+a**8/40320))
        rhs=(max(s,min(1,R-a)-sl)+2*t*s)*W/(1-W**2/2)
        if lhs<rhs:end=t
    assert (1+high)*W+2*end*b<P
    def test(c,room):
        if sqrt(sum(v*v for v in c))*x < room:return True
        scale=up((1-z)/2*sqrt(Q(h)/sum(v*v for v in c)))
        for k in (100,85,120,65,140):
            t=scale*k/100
            for j in (0,-25,25,-40,40,-65,65,-10,10):
                d=sqrt(z)+j*(1-z)/200
                price=0
                for v in c:
                    y=t*v+d
                    price+=max((y-1)**2,(y-z)**2/z)
                if price*s < room*(4*J*t):return True
        return False
    def stride(p):
        if gcd(h,p)!=1:return False
        inv=pow(p,-1,h)
        def row(i,k):
            return Q(2*((k-i)*inv%h)-(h-1),2*h)
        for t in range(1,end+1):
            for q in (low,high):
                c=[row(0,k)-q*row(t,k) for k in range(h)]
                if not test(c,2*t*P/h-H*abs(q-1)):return False
        return True
    good=[stride(p) for p in range(h)]
    return [p for p in range(h) if good[(-p)%h] and good[(p+1)%h]]

if __name__=='__main__':
    for h in range(9,22,2):
        out=allowed(h,Q(3,4))
        assert h//2 in out
        print(h,out)
        for num in ((80,) if h<=15 else (85,)):
            out=allowed(h,Q(num,100))
            allpairs=[p for p in range(h) if gcd(h,p*(p+1))==1]
            if out==allpairs:
                print(' all eligible',len(out),num)
                break
        assert out==allpairs
