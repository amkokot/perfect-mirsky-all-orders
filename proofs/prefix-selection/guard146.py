from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import bridge51 as w
from fractions import Fraction as Q
import itertools, math
assert __debug__
P=w.P
B=P+Q(1,10**12)
c=w.cs(B/18)
a=[Q(v,1000) for v in [1000,990,980,970,960,950,940,930,920,910,900,890,810,810,810,520,520,520]]
def up(x):return w.poly(x,0,13)
def low(x):return w.poly(x,0,12)
def major(v,s=0):
    # v and s in millionths. Positive definiteness by cycle continuants.
    n=len(v)
    r=min(13*n%36,36-13*n%36)
    assert not s or n==13
    s=Q(s,10**6)
    d=[2*(c-s-Q(int(t),10**6)) for t in v]
    t=1+s*s-2*s*low(11*B/(18*13))
    # real part of (exp(i*11pi/(18*13))-s)^13
    if s:
        corner=sum(math.comb(n,k)*(-s)**(n-k)*(
            low(k*11*B/(18*13)) if (n-k)%2 else up(k*11*P/(18*13))) for k in range(n+1))
    else:corner=w.cu(r*P/18)
    seq=d[::2]+d[1::2][::-1]
    def path(seq):
        x,y=0,1
        for z in seq:x,y=y,z*y-t*x
        return y
    assert all(path(seq[:k])>0 for k in range(1,n))
    assert path(seq)-t*path(seq[1:-1])-2*corner>0
def lower(v,i):
    return sum(Q(int(q),10**6)*(a[i+j]**2 if q>0 else 1) for j,q in enumerate(v))

def partition():
    v=[20100,9932,24632,40705,-1,7271,35292,0,0,0]
    major(v)
    u=[35124,35124,-1,-1,-1]
    major(u)
    dp=[[(0,[])]]
    for j in range(1,19):
        opts=[]
        for i in range(j):
            n=j-i
            r=min(13*n%36,36-13*n%36)
            d=c-w.cu(r*P/(18*n)) if r!=n else 0
            cost=d*sum(x*x if d>=0 else 1 for x in a[i:j])
            if j==18 and n==10:cost=max(cost,lower(v,8))
            if j==18 and n==5:cost=max(cost,lower(u,13))
            for val,part in dp[i]:
                opts.append((val+cost,part+[n]))
        dp.append(sorted(opts)[:2])
    print(dp[-1])
    assert dp[-1][0][1]==[13,5] and dp[-1][1][0]>=0
    assert 18*(1-c)<Q('.274')

def test(m,s,eta,v,u,bound):
    major([q if j<13-m else q-eta for j,q in enumerate(v)],s)
    major([q+eta if j<m else q for j,q in enumerate(u)])
    result=(lower(v,0)+lower(u,13))*10**6/(2*eta)
    print(m,s,float(result))
    assert result>Q(bound)
partition()
test(1,0,47000,[-6289]*2+[-388]*2+[-1]*9,[-1,22991,-1,-1,-1],'.018')
test(2,0,26000,[-6908,-980,-980]+[-1]*10,[9124,9124,-1,-1,-1],'.059')
test(3,0,17000,[-4405,-4405]+[-1]*11,[5547,14838,-1,-1,-1],'.130')
test(1,380000,25000,[-5996]*4+[-4130]*2+[-1]*7,[10124,35124,-1,-1,-1],'-.052')
test(2,380000,13000,[-6154]*5+[-103]*2+[-1]*6,[22124,22124,-1,-1,-1],'-.076')

for m,eta,weak,base,X,W in [(1,'.025','.052','.018','.274','3.79'),(2,'.013','.076','.059','.211','5.07')]:
    eta,weak,base,X,W=map(Q,(eta,weak,base,X,W))
    z=Q('.81')
    J=2*eta*(Q('.13')+weak)/Q('.38')
    assert J<z*z*(1-w.cu(Q('.4')))
    assert Q(1,2)-Q('.4')**2/24>Q('.49')
    assert J<Q('.49')*z*z*X**2 and 13*X**2<(2*P)**2
    for missing in itertools.combinations(range(12),m-1):
        A=[i for i in range(12) if i not in missing]
        for bits in itertools.product((0,1),repeat=len(A)):
            if any(bits[j]>bits[j+1] and A[j+1]==A[j]+1 for j in range(len(A)-1)):continue
            u=[0]*13
            for i,q in zip(A,bits):
                t=i
                while t!=(i+4+q)%13:
                    u[t]+=2*q-1
                    t=(t+5)%13
            assert sum(v*v for v in u)-Q(sum(u)**2,13)<W**2
    L=(13-m)*P/13-W*X
    assert L>0 and base+Q('.49')*z*L*L/(13-m)>Q('.130')
assert 13*Q('.81')*(1-w.cu(P/13))>Q('.130')
print('PASS')
