"""Finite wiring checks for two tail prices. Run with assertions."""
from itertools import permutations
from fractions import Fraction as Q
def profiles(a,b):
    # b includes the radius. Unit head weight c, so b_i = c a_i there.
    h=len(a)-2
    c=b[0]//a[0]
    assert h>=1 and c>0 and all(b[i]==c*a[i] for i in range(h))
    assert all(x>=y>0 for z in [a,b] for x,y in zip(z,z[1:]))
    # Unoriented alternating head path, endpoints h and h-1.
    common=[] if h==1 else [c*a[0]*a[1]]+[c*a[i-2]*a[i] for i in range(2,h)]
    z,w=(a[h-2],a[h-1]) if h>=2 else (a[0],a[0])
    for p,q in [(h,h+1),(h+1,h)]:
        u,v=c*a[p],b[q]
        yield sorted(common+[b[p]*a[q],z*max(u,v),w*min(u,v)],reverse=True)
def majorizes(v,u):
    x=y=1
    for a,b in zip(v,u):
        x*=a;y*=b
        if x<y:return False
    return x==y
def exercise(a,b):
    n=len(a)
    cand=list(profiles(a,b));seen=set();count=0
    for p in permutations(range(n)):
        if any(max(p[:j])<j for j in range(1,n)):continue
        u=sorted([b[i]*a[p[i]] for i in range(n)],reverse=True)
        assert any(majorizes(v,u) for v in cand)
        count+=1
        i=0
        for k in range(1,n+1):
            i=p[i]
            if not i:break
        if k==n:seen.add(tuple(u))
    assert all(tuple(v) in seen for v in cand)
    return count
if __name__=='__main__':
    assert __debug__
    count=0
    for n in range(3,8):
        a=list(range(13,13-n,-1))
        for u,v in [(11 if n>=5 else 10,1),(4,3),(10,9),(9,9),(8,7),(2,1)]:
            count+=exercise(a,[10*x for x in a[:-2]]+[u*a[-2],v*a[-1]])
    a=[10,4,2,1];b=[100,40,18,2]
    count+=exercise(a,b)
    A,B=profiles(a,b)
    assert (sum(A),sum(B))==(626,624)
    for t in (A,B):assert t[-1]*sum(Q(1,x) for x in t[:-1])<1
    assert (sum(A)-2*A[-1],sum(B)-2*B[-1])==(610,616)
    print('PASS',count,'indecomposable comparisons and strict reversal')
