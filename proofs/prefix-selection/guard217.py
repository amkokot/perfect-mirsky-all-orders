from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from bridge51 import *

h=10
p=1
a=[Q(i,1000) for i in [1000,992,985,977,970,963,956,948]+[890]*2]
z=a[-1]
G=Q('.260')
u=Q('.031')
R=Q('.073')
r=Q('.005')
b=dn(P/h)
B=up((P+Q(1,10**12))/h)
assert (P+Q(1,10**12))*2*Q('.44')/90<u
assert Q('.12')<b/2
cap=Q('1.3')
assert z*(1-cu(cap))>Q('.555')
assert z*(Q(1,2)-cap**2/24)*(2*P)**2/h>Q('.555')
assert 3*P-h*Q('.12')>2*(P+Q(1,10**12))
L=[([Q(1)]*k+a[k:]) for k in range(h+1)]
D=sqrt(max(sum(v*v for v in l)-sum(l)**2/h for l in L))
Z=sum(1/x for x in a)-1
w=[]
for j in range(h):
    c=[-int(i<h-1-j)+int(h-1-j<=i<h-1) for i in range(h)]
    t=(h-1-j+p)%h
    while t!=(h-1+p)%h:
        c[t]+=1
        t=(t+p)%h
    w.append(sqrt(sum(v*v for v in c)-Q(sum(c)**2,h)))
assert B/z<Q('.42')
assert Q(1,2)-Q('.42')**2/24>Q('.49')
assert Q('.42')*(P+Q(1,10**12))<2

def params(y):
    t=B-y
    C=h*(1-cs(t))
    S=h*y*u/cs(B)
    A=z*(Q(1,2)-(cap**2+2*cap*(B+y)+3*(B+y)**2)/24)
    assert A>0
    d=D*su(t)
    alt=2*sum(a)*sn(b)*sn(y)-(D*su(B+y))**2/(4*A)
    return y,C,S,A,d,alt

def bound(x,X,v):
    y,C,S,A,d,alt=v
    gain=A*max(0,x-d/(2*A))**2-d**2/(4*A)
    delta=min(gain,alt,Q('.555')-C)
    K=K2=0
    if X is not None:
        linear=min((h-1)*(b-y)+2*j*y-w[j]*X for j in range(h))
        K=Q('.49')*max(0,linear)**2/Z
        L=(h-2)*(b-y)-(sqrt(h-2)+sqrt(h))*X
        K2=Q('.49')*z*max(0,L)**2/(h-2)
    price=max(0,C+delta-K,(C+delta-K2)/2,(C+delta)/3)
    return min(P0+delta-S-P0*price/G for P0 in (r,R))

test=[params(Q(i,1000)) for i in range(121)]
def verify(i,j):
    x=Q(i,1000)
    X=Q(j,1000) if j else None
    y=max(0,min(120,round(.34*(i-205))))
    for k in sorted(range(121),key=lambda k:abs(k-y)):
        if bound(x,X,test[k])>0:return 1
    assert j and j>i+1,(i,j)
    m=(i+j)//2
    return verify(i,m)+verify(m,j)
print('PASS',verify(0,600)+verify(600,None))

V=Q('.979')
c=Q('.09')
psi=Q('.50')
assert psi<2*P/10
assert (1-Q('.0073'))*cs(2*(P+Q(1,10**12))*(Q(1,9)-Q('.56')/90)-psi)>V
assert V>cu(P/9)
def det(a):
    x,y=0,1
    for v in a:x,y=y,2*v*y-x
    return y
for j in range(1,9):
    alpha=j*psi
    if alpha>P:alpha=2*P-alpha
    if j==1:
        assert V-c>cu(alpha)
        continue
    a=[V]*(j-1)+[V-c]
    assert all(det(a[:l])>0 for l in range(1,j))
    assert det(a)-det(a[1:-1])>2*cu(alpha)
assert Q('.005')/G<c*Q('.4')/(1+c*Q('.4'))
assert 10*(1-cs(B))<Q('.490')
print('tail PASS')
