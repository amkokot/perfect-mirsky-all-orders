"""Two endpoint prices at a common interpolation. Rational verification."""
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
    X=up(R/2*sqrt(n/(1-((1-z)/(1+z)+R*R/6)**2)))
    T=B+R
    for _ in range(5):
        J=dn(Q(1,2)-(cap**2+2*cap*T+3*T**2)/24)
        assert J>0
        L=up(X*sqrt(2*(1+S*R/6)/(z*J)))
        cap=min(cap,B+3*R+L)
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
        return up(R*cost+L*sqrt(norm)+7*sum(abs(x) for x in v))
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

def uniform():
    import local_grid
    for n in range(9,21):
        G=[]
        for r in range(1,(n+1)//2):
            cap=test(n,r,Q('.82'))
            if not cap:
                assert 2*r+1==n and r in local_grid.allowed(n,Q('.75'))
            G.append(cap or 0)
        print(n,*G)
if __name__=="__main__":uniform()
