"""Prescribed cycle costs on the first 18 ranks. Uses win from bridge51."""
from pathlib import Path
import hashlib
from fractions import Fraction as Q
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import bridge51 as w
assert __debug__
P=w.P
def cos(x):return w.cs(x)
def upper(x):return w.cu(x)
b=P/18
B=(P+Q(1,10**12))/18
C=cos(B)
def check(charges,r):
    n=len(charges)
    a=[2*(C-Q(x,10**5)) for x in charges]
    def path(seq):
        x,y=0,1
        for c in seq:x,y=y,c*y-x
        return y
    seq=a[::2]+a[1::2][::-1]
    assert all(path(seq[:i])>0 for i in range(1,n))
    assert path(seq)-path(seq[1:-1])-2*upper(r*b)>0

def proof(k,L,z,special):
    assert len(L)==15 and L[0]==1000
    low=[Q(t,1000)**2 for t in L+[520]*3]
    high=[Q(1)]*17+[Q(z,1000)**2]
    best=[0]
    for j in range(1,19):
        opts=[]
        for i in range(j):
            n=j-i
            r=n*k%36
            r=min(r,36-r)
            d=C-upper(r*b/n) if n!=r else 0
            cost=d*sum((low if d>=0 else high)[i:j])
            if j==18 and n in special:
                v=special[n]
                assert len(v)==n
                check(v,r)
                cost=max(cost,sum(Q(x,10**5)*(low if x>=0 else high)[i+t] for t,x in enumerate(v)))
            opts.append(best[i]+cost)
        best.append(min(opts))
    print('costs',k,[int(x*10**6) for x in best])
    assert best[-1]>=0
    assert 18*(1-C)<Q(274,1000)

L=[1000,991,983,973,964,958,948,941,934,924,916,909,899,895,820]
K=L[:13]+[820,820]
proof(13,L,735,{5:[9820,96,0,0,-4150]})
proof(11,K,1000,{11:[1400,753,119,236,1984,1850,0,0,0,0,0],4:[16000,0,0,0]})

def guard(h,r,L,z,p,q,tl,tu,delta,rate,gap):
    a=Q(delta)+Q(rate)*Q(tl)
    b=Q(delta)+Q(rate)*Q(tu)
    c=w.cs((P+Q(1,10**12))/h)
    s=w.sn(P/h)
    def ratio(x,out):
        x=abs(x)
        assert x<Q(1,2)
        return w.su(2*x*(P+Q(1,10**12))/h)/s if out else c*w.sn(2*x*P/h)/w.su((P+Q(1,10**12))/h)
    p,q=Q(p),Q(q)
    assert 2*p-1<(-ratio(a,True) if a<0 else ratio(a,False))
    assert 2*q-1>(ratio(b,True) if b>0 else -ratio(b,False))
    Y,D,span,alt=w.win(L+[z]*(h-len(L)),r,p,q)
    assert Y<=4*s*min(p,1-q)
    g=h*(1-c+w.su((P+Q(1,10**12))/h)*Y)
    print(h,r,z,'gap tests',float(g),float(alt))
    if gap:assert max(g,alt)<=Q(gap,1000)

for h,z,p,q,g in [(18,735,'.115','.16',300),(19,720,'.44','.52',310),(20,720,'.79','.85',0)]:
    guard(h,6,L,z,p,q,'.4','.48',Q(h,3)-Q(13,2),Q(h,60),g)

# Check the tilt normalization in the earlier full-height theorem too.
for n in range(9,21):
    for z,k in [(760,20),(820,10),(870,5)]:
        t=Q(k,100)
        u=w.win([1000]+[z]*(n-1),1,t,1-t)
        assert u and u[0]<4*t*w.sn(P/n)
assert Q('.0114')<4*Q('.024')*w.sn(P/14)
print('tilts pass')
