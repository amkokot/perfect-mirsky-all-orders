"""Weighted variance in the common interpolation. Rational verification."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from bridge51 import Q, P, dn, up, sn, su, cs, cu, sqrt, slopes, ceil
from functools import lru_cache
assert __debug__
@lru_cache(None)
def coeff(n,r,j,run):
    def proposal(q):
        C=slopes(n,r,.5,Q(q),j)
        return [[Q(round(sum(row[(i-k)%n] for k in range(run))*10**9),10**9) for i in range(n)] for row in C]
    return proposal(0),proposal(1)
def test(n,r,z):
    b=dn(P/n);B=up((P+Q(1,10**12))/n)
    S=su(B)
    R=up(S*(1/z-1)*sqrt(1/(1-(S/z)**2)))
    assert S**2*(1-z)/(2*(z*z-S*S))<1-cu(b)
    loss=n*(1-cs(B))
    assert S<z and loss<z*(1-cu(Q('1.5'))) and sqrt(n*loss/(z*Q('.41')))+n*R<3*P
    cap=up(Q('1.5')+2*R)
    T=B+R
    # Weighted variance and an angular range depending on mean radius.
    assert S*S/(2*z*(1-(S/z)**2))<1
    def bounds(mu0,mu):
        V=n*mu*(1-mu0)*(mu-z)/z
        width=up(S*mu*(1/z-1)*sqrt(1/(1-(S*mu/z)**2)))
        assert width<=R
        var=up(S*S*V/(1-(S*mu/z)**2))
        cap=Q('1.5')+2*width
        for _ in range(5):
            J=dn(Q(1,2)-(cap**2+2*cap*T+3*T**2)/24)
            assert J>0
            L=up(sqrt(2*var*(1+S*width/6)/(z*J)))
            cap=min(cap,B+3*width+L)
        return width,L
    pts=[z+(1-z)*i/48 for i in range(49)]
    regions=[bounds(l,h)for l,h in zip(pts,pts[1:])]
    def price(q,j=1,run=1):
        a,d=coeff(n,r,j,run)
        v=[Q(int(i<run))-Q(run,n)-q*(int(i==j)-Q(1,n)) for i in range(n)]
        cost=norm=0
        for k,m in enumerate((-r,r+1)):
            row=[x+q*(y-x) for x,y in zip(a[k],d[k])]
            mu=sum(row)/n
            for i,c in enumerate(row):
                c-=mu
                v[i]+=c;v[(i+m)%n]-=c
                cost+=abs(c);norm+=c*c
        return up(max(D*cost+L*sqrt(norm) for D,L in regions)+7*sum(abs(x) for x in v))
    D=price(0)
    if D>Q('.6'):return
    H=up(((1-z)/2+D**2/6)*D/(z*cs(D)))
    W=up(D+H)
    if W>Q('.65'):return
    high=up((1+W*W*(1/z**2-1)/5)/z)
    while high*W<1 and sn(high*W)<su(W)/z:high+=Q(1,1000)
    if high*W>=1:return
    end=0
    for j in range(1,(n-1)//2+1):
        angle=(2*j+1)*b
        if z*(cs(B)-cu(angle))*cs(W)<(max(S,min(1,P+Q(1,10**12)-angle)-sn(b))+2*j*S)*W:end=j
    if (1+high)*W+2*end*B>P:return
    for j in range(1,end+1):
        if W>2*j*b:return
        if (1+high)*D+(high-1)*H<=2*j*b:continue
        if price(high,j)+(high-1)*H>2*j*b:return
    span=max(price(0,0,j) for j in range(1,n//2+1))
    alt=up(1-cs(B)*cs(W)+2*S*((1+z)*span/2+((1-z)/2+W**2/6)*n*W/2))
    return ceil(1000*max(loss,alt))


def full():
    import local_grid
    for n in range(8,16):
        for r in range(1,(n+1)//2):
            cap=test(n,r,Q('.79'))
            if not cap:
                assert 2*r+1==n and r in local_grid.allowed(n,Q('.75'))
        print('full',n)
def prices():
    for h,r,z,cap in [
        (11,2,760,513),(11,2,770,476),(11,2,780,446),
        (11,4,760,476),(11,4,770,446),
        (12,4,770,415),(12,4,780,409),
        (13,5,770,385),(13,5,780,378),
        (13,2,770,428),(13,2,780,398),(13,2,790,378),
        (14,2,770,416),(14,2,780,387),(14,2,790,360),(14,2,800,352),
        (14,5,780,352),
        (10,1,770,665),(10,1,780,618),(10,1,790,574),(10,1,800,533),
        (10,3,770,535),(10,3,780,495),(10,3,790,490),
        (8,1,780,707),(8,1,790,655),(8,1,800,609)]:
        v=test(h,r,Q(z,1000))
        assert v and v<=cap
        print(h,r,z,cap)
if __name__=="__main__":
    full()
    prices()
    print('PASS')
