"""Cross-test a winning odd cycle at the negative real support. Assertions required."""
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache
P=Q(3141592653589793,10**15)
E=Q(1,10**11)
assert __debug__
@lru_cache(None)
def cosq(u):
    x=((u+1)%2-1)*P
    y=sum((-1)**i*x**(2*i)/factorial(2*i)for i in range(16))
    return Q(y*10**13//1,10**13)
def lo(u):return cosq(u)-E
def hi(u):return cosq(u)+E

for n,i,tau,mu in [
    (12,7,0,[0]*6),
    (12,9,920,[999,857,682,0]),
    (12,11,170,[999,945]),
    (10,7,1270,[999,639,420,0]),
    (10,9,235,[999,926])]:
    j=n-i
    t=Q(tau,10000)
    L=1-Q(1,n)
    c=lo(Q(1,n));d=lo(Q(1,n-1))
    r=i//2
    G=[c-hi(Q(2*k,i)-L) for k in range(i)]
    H=[c-hi(Q(2*k,j)-L) for k in range(j)]
    a=-G[r];b=H[j//2];g=min(G[:r]+G[r+1:])
    assert min(a,b,g)>0 and b==min(H)
    assert len(mu)==j+1
    for m in range(j+1):
        # At least max(0,2-m) nontight internal edges.
        h=Q(i-m,i)
        s=max(0,2-m)
        f=(h-Q(s,i))*hi(Q(1,i))+Q(s,i)*hi(Q(3,i))
        u=b*Q(mu[m],1000)
        A=a-u*t
        q=Q(m*m,i*j)
        Y=(h-f*f)/g+q/(b-u)
        if j>1:Y+=(1-h-q)/(min(H[:j//2]+H[j//2+1:])-u)
        else:assert 1-h==q
        assert A>0 and d>f and d-f>A*f/g and (d-f)**2>A*Y,(n,i,m)
    # Zero defects gives one of the two rigid shifts.
    assert i==n-1 or d>hi(Q(1,i))
    # Exactly one defect, either a hole or an internal wrong edge.
    for m in (0,1):
        for v in range(i):
            rows={2*y%i:(2*y+1-2*(y<=v))%i for y in range(1,i)}
            assert len(set(rows.values()))==i-1
            if not m:
                rows[0],=set(range(i))-set(rows.values())
                if rows[0] in (1,i-1):continue
            f=sum(-lo(Q(2*r*(w-y),i))for y,w in rows.items())/i
            Y=0
            for k in range(i):
                if k==r:continue
                args=[k*w-r*y for y,w in rows.items()]
                Y+=sum(hi(Q(2*(x-y),i))for x in args for y in args)/(i*i*G[k])
            u=b if m==0 else (b*Q(3,4) if j==1 else 0)
            if m:Y+=sum(1/(i*j*(z-u))for z in H)
            assert d>f and (d-f)**2>(a-u*t)*Y,(n,i,m,v)
    print("PASS",n,i,j,t)

for n,top,guard in [(12,440,570),(10,460,590)]:
    z=Q(top,1000);y=Q(guard,1000)
    for i in range(3,n,2):
        if 2*i<=n:continue
        for j in range(1,n-i+1,2):
            a=hi(Q(1,i)-Q(1,n))-lo(Q(1,n))
            b=lo(Q(1,n))-hi(Q(1,j)-Q(1,n))
            bound={ (12,7,5):0,(12,9,3):Q(92,1000),(12,11,1):Q(17,1000),
                    (10,7,3):Q(127,1000),(10,9,1):Q(235,10000)}.get((n,i,j),a/b)
            assert z*z+(j-1)*y*y>=i*bound,(n,i,j)
    print("PASS last",n,top,guard)
