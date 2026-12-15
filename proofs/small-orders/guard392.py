from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from bridge51 import *
from math import gcd
assert __debug__
def guard(h,p,L,E,u,vmax,ymax,tests):
    a=[Q(v,1000) for v in L]
    z=a[-1]
    b=dn(P/h)
    B=up((P+Q(1,10**12))/h)
    Y=Q(ymax,1000)
    cap=Q('1.4')
    assert z*(1-cu(cap))>Q('.46')
    assert z*(Q(1,2)-cap**2/24)*(2*P)**2/h>Q('.46')
    assert 3*P-h*Y>2*(P+Q(1,10**12))
    assert b-Y>u
    lists=[[Q(1)]*i+a[i:] for i in range(h+1)]
    D=sqrt(max(sum(v*v for v in l)-sum(l)**2/h for l in lists))
    g=gcd(p,h)
    W=[]
    for j in range(h):
        opts=[]
        for m in range(0,j+1,g):
            k=h-1-j+m
            if not k:continue
            c=[-int(i<h-1-j)+int(h-1-m<=i<h-1) for i in range(h)]
            t=(h-1-m+p)%h
            while t!=(h-1+p)%h:
                c[t]+=1
                t=(t+p)%h
            w=sqrt(sum(v*v for v in c)-sum(Q(sum(c[i::g])**2*g,h) for i in range(g)))
            Z=sum(1/x for x in a[-k:])
            opts.append((k,m,w,Z))
        W.append(opts)
    scale=10**9
    def lo(x):return int(x*scale//1)
    def hi(x):return -lo(-x)
    def params(tick):
        y=Q(tick,1000)
        t=B-y
        C=h*(1-cs(t))
        S=(E+(t-u)**2/2-(1-cu(b-y)))
        S=min(max(h*S,sum(a)*S),h*y*vmax/cs(B))
        A=z*(Q(1,2)-(cap**2+2*cap*(B+y)+3*(B+y)**2)/24)
        assert A>0
        d=D*su(t)
        alt=2*sum(a)*sn(b)*sn(y)-(D*su(B+y))**2/(4*A)
        weights=[[(lo(k*(b-y)+2*m*y),hi(w),hi(Z)) for k,m,w,Z in row] for row in W]
        return hi(C),hi(S),lo(A),hi(d),lo(alt),weights
    table=[params(i) for i in range(0,ymax+1,2)]
    def bound(i,j,arg):
        C,S,A,d,alt,weights=arg
        x=i*(scale//1000)
        gain=(max(0,2*A*x//scale-d)**2-d*d)//(4*A)
        delta=min(gain,alt,46*scale//100-C)
        K=0
        if j:
            def price(l,w,Z):
                U=max(0,l-w*j//1000-1)
                U=min(U,41*lo(z)*Z//(100*scale))
                return 49*U**2//(100*Z)
            K=min(max(price(*v) for v in row) for row in weights)
        return S-delta,max(0,C+delta-K,(C+delta+1)//2)
    from functools import lru_cache
    @lru_cache(None)
    def terms(i,j):
        return [bound(i,j,v) for v in table]
    assert Q(1,2)-Q('.48')**2/24>Q('.46') and sn(Q('.48'))>Q('.98')*Q('.41')
    assert Q('.98')*Q('.41')*(P+Q(1,10**12))<2
    out=[]
    for G in tests:
        r=110
        def verify(i,j):
            def ok(A,C):return all((P0*scale-1000*A)*G>P0*C*1000 for P0 in (r,hi(1000*h*E+Q(1,10**11))//scale+1))
            if any(ok(A,C) for A,C in terms(i,j)):return 1
            if not j or j==i+1:raise ValueError((i,j))
            m=(i+j)//2
            return verify(i,m)+verify(m,j)
        def works(x):
            nonlocal r
            r=x
            try:
                verify(0,600)+verify(600,None)
                return True
            except ValueError:return False
        lo0,hi0=0,111
        while hi0-lo0>1:
            mid=(lo0+hi0)//2
            if works(mid):hi0=mid
            else:lo0=mid
        out.append(hi0)
    return out
tests=[170,180,190,200,210,218,225,230,240,245,250,260,270,280,290,300]
rows=[]
for l,u,E in [(274,366,81),(366,401,87),(401,426,93),(426,440,96),(440,460,98),(460,488,97)]:
 for L in [[1000,990,980,970,960,950,940,850,850,750,660],[1000,990,980,970,960,950,940,920,920,820,720],[1000,990,980,970,960,950,940,920,920,850,800]]:
    z0=2*P*(1024-u)/(1024*99)
    z1=2*(P+Q(1,10**12))*(1024-l)/(1024*99)
    result=guard(11,6,L,Q(E,10000),z0,z1,210,tests)
    print(l,u,E,L[-1],result,flush=True)
    rows.append([l,u,E]+L+result)
print('static const int tab[][30]={'+','.join('{'+','.join(map(str,row))+'}' for row in rows)+'};')
