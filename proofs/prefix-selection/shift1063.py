"""Weighted variance in the common interpolation. Rational verification."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from bridge51 import Q, P, dn, up, sn, su, cs, cu, sqrt, slopes, ceil
assert __debug__
def test(n,r,floors):
    a=[Q(v,1000)for v in floors]
    assert len(a)==n and a[0]==1 and a==sorted(a,reverse=True)
    z=a[-1]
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
    def bounds(mu0,mu,V):

        width=up(S*mu*(1/z-1)*sqrt(1/(1-(S*mu/z)**2)))
        assert width<=R
        var=up(S*S*V/(1-(S*mu/z)**2))
        cap=Q('1.5')+2*width
        for _ in range(5):
            J=dn(Q(1,2)-(cap**2+2*cap*T+3*T**2)/24)
            assert J>0
            L=up(sqrt(2*var*(cu(b)+S*width/3)/(z*J)))
            cap=min(cap,B+3*width+L)
        return width,var,up((cu(b)+S*width/3)/J)
    def variance(v):return (sum(v)/n)**2*sum(1/t for t in v)-sum(v)
    corners=[[Q(1)]*k+a[k:]for k in range(n+1)]
    regions=[bounds(sum(v)/n,sum(w)/n,max(variance(v),variance(w)))for v,w in zip(corners,corners[1:])]
    def price(q,j=1,run=1):
        import numpy as np
        M=10**7
        def enc(t):return int(ceil(t*M))
        probes=[]
        v=[Q(int(i<run))-Q(run,n)-q*(int(i==j)-Q(1,n)) for i in range(n)]
        abs0=sum(abs(u)for u in v)
        for t in (1,*range(25,1000,25),999):
            cand=slopes(n,r,t/1000,q,j)
            dif=v.copy()
            rec=[]
            for row,m in zip(cand,(-r,r+1)):
                c=[Q(round(10**9*sum(row[(i-l)%n] for l in range(run))),10**9)for i in range(n)]
                avg=sum(c)/n;c=[x-avg for x in c]
                for i,y in enumerate(c):
                    dif[i]+=y;dif[(i+m)%n]-=y
                rec.append(enc(sqrt(sum(u*u/bb for u,bb in zip(sorted(map(abs,c)),a)))))
                rec.append(sum(map(abs,c)))
            cost=7*sum(map(abs,dif))
            for move in [False,True]:
                probes.append([rec[0],rec[2],enc(rec[1]/2),enc(rec[3]/2),
                               enc(abs0/2 if move else 0),int(move),enc(cost)])
        data=np.asarray(probes,dtype=np.int64)
        assert np.all((0<=data)&(data<=60*M))
        A,B0,U,V,T0,motion,R0=data.T
        worst=0
        # Work per sign and per interval in x. Convex loss budgets.
        for wid,Y,CJ in regions:
            p=np.arange(-400,400,dtype=np.int64)
            def root(sign):
                b1=enc(CJ*Y)
                b2=int(z*Y*M)
                assert 0<=b1<=M and 0<=b2<=M
                def budget(k):return (400+sign*k)*400*b1-(400**2-k*k)*b2
                import math
                u=np.maximum(budget(p),budget(p+1))
                return np.array([1+math.isqrt(max(0,int(y))*M//(400**2))for y in u])[:,None]
            w0=enc(wid)
            assert 0<=w0<=M
            hi=np.maximum(-p,p+1)[:,None]
            def rate(b):return (w0*b+399)//400
            old=rate(400+hi)*(U+V)
            shifted=rate(400-p[:,None])*U+rate(401+p[:,None])*V+rate(hi)*T0
            values=root(-1)*A+root(1)*B0+np.where(motion,shifted,old)+R0*M
            worst=max(worst,int(values.min(1).max()))
        return Q(worst,M*M)
    D=price(0)
    if D>Q('.6'):return
    H=up(((n-sum(a))*D+n*D**3/6)/(sum(a)*cs(D)))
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
    print("offsets",float(D),float(H),end,flush=True)
    for j in range(1,end+1):
        if W>2*j*b:return
        if (1+high)*D+(high-1)*H<=2*j*b:continue
        if price(high,j)+(high-1)*H>2*j*b:return
    span=max(price(0,0,j) for j in range(1,n//2+1))
    alt=up(1-cs(B)*cs(W)+2*S*((1+z)*span/2+((1-z)/2+W**2/6)*n*W/2))
    return ceil(1000*max(loss,alt))



if __name__=="__main__":
    for h,r,L,k in [
      (11,3,[1000,977,955,932,911,890,870,850,827,710,710],475),
      (11,3,[1000,977,955,932,911,890,870,850,827,720,720],446),
      (9,3,[1000,980,960,940,920,900,795,730,730],553),
      (9,1,[1000,977,955,933,910,765,765,765,765],543),
      (8,1,[1000,976,952,928,904,780,780,780],609),
      (7,1,[1000,976,952,928,904,780,780],694)]:
        cap=test(h,r,L)
        assert cap and cap<=k
        print("PASS",h,r,L[-1],cap)
