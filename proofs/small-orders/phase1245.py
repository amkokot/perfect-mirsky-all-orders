"""Standalone rational replay for the two-mark phase cover. No solver."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from functools import lru_cache
import json
assert __debug__
P=Q(3141592653589793,10**15)
e=Q(1,10**11)
def dist(x):return abs((x+P)%(2*P)-P)
@lru_cache(None)
def cos(x):
    y=dist(x)
    assert abs(x)<40
    c=sum((-1)**i*y**(2*i)/factorial(2*i)for i in range(16))
    return Q(c*10**14//1,10**14)
def sin(x):return cos(P/2-x)
L=11*P/12;R=P;B=(L+R)/2
def project(arg):return (976787*cos(arg-B)+19214*sin(arg-B))/10**6
assert project(L)+3*e<cos(P/12) and project(R)+3*e<cos(P/13)
m=[1000,976,948,925,898,877,851,829,805,800,800]
assert sum(m)==9709 and sum(Q(1000,k)for k in m)<Q(1254,100)
for w in (Q(2970,1000)-L,R-Q(3051,1000)):
    assert w>0 and (sin(w)-e)*sum(m)>835
r0=Q(9769,10000)
F=Q(105243,100000)
assert F**2>1+Q(328,1000)**2
endpoints=[(Q(u,1000),Q(l,1000))for u,l in [(800,10185),(875,10765)]]
def envelope(u):return 10185+(u-800)*Q(580,75)
for k,start in [(3,800),(2,861)]:
    slope=1+sum(F**j/r0**p for j in range(1,k+1)for p in range(2))
    assert slope<=Q(580,75)
    assert 1000*(10-2*k)+slope*start<=envelope(start)
assert 11+(11-Q(10185,1000))/Q(8,10)<=Q(1202,100)
def loss(d,q,w):
    if not w:return Q(0)
    T=max(0,dist(d)-e)
    s=min(Q(18,100),Q(3,5)*w,T/(Q(21,20)*q))
    return s*(T-Q(21,40)*q*s)
def check(price,x,y,phi):
    alpha,b,c,v,t=[Q(i,10**6)for i in price]
    assert 2970<=1000*alpha<=3051 and 0<b<=1 and 0<c<=1
    assert -7<=v<=9 and -7<=t<=9
    f=[v,t];w=[b,c];z=[x,y];a=[0,phi]
    assert x>0 and y>=0
    E=project(alpha)-1-2*e
    assert E+Q(21,40)*Q(18,100)**2/Q(8,10)<0
    G=sum(w[i]*z[i]*(project(f[i]-a[i])-2*e)for i in range(2))
    arr=[[w[i]*z[j]*(cos(f[i]-a[j])+e)for j in range(2)]for i in range(2)]
    H=loss(11*alpha,Q(1202,100)*Q(101,105),Q(800,1000))
    M=[]
    for u,l in endpoints:
        m=[H-arr[0][j]-arr[1][1-j] for j in range(2)]
        for i in range(2):
            for j in range(2):
                k=Q(800,1000)*w[i]
                S=Q(1102,100)*Q(101,105)+1/k+(1/z[j] if z[j] else 0)
                V=loss(11*alpha+f[i]-a[j],S,min(k,z[j]))
                m.append((1-w[i])*u-z[j]+V-arr[1-i][1-j])
        m.append((2-b-c)*u-x-y)
        M.append(E*l+G+min(m))
    assert min(M)>0,(price,x,y,phi,float(min(M)))
    return min(M)
def visit(tree,box):
    if len(tree)==3:
        i,t1,t2=tree
        assert i in (0,1,2)
        a=box.copy();b=box.copy()
        a[2*i+1]=b[2*i]=(box[2*i]+box[2*i+1])//2
        n,v=visit(t1,a);m,w=visit(t2,b)
        return n+m,min(v,w)
    assert len(tree)==5 and all(type(i)==int for i in tree)
    x,X,y,Y,p,q=box
    assert x<X and y<Y and p<q and q-p<=9000
    h=(q-p)*Q(1,20000)
    u=Y+((Y*(q-p)**2+699999999)//700000000)
    assert u*(1-h*h/2)>=Y
    return 1,min(check(tree,Q(a,10000),Q(b,10000),Q(c,20000))
                 for a in [x,X]for b,c in [(y,2*p),(Y,2*p),(y,2*q),(Y,2*q),(u,p+q)])
data=json.loads(Path(__file__).with_name('cover1245.json').read_text())
assert sorted(i for i,t in data)==list(range(7)) and 62840>20000*P
out=[visit(t,[5350,6250,0,2100,9000*i,min(9000*i+9000,62840)]) for i,t in data]
print('PASS',sum(n for n,v in out),'leaves, minimum times 10^9 rounded down',min(v for n,v in out)*10**9//1)
endpoints=[(Q(875,1000),Q(11))]
data=json.loads(Path(__file__).with_name('high1245.json').read_text())
assert sorted(i for i,t in data)==list(range(7))
out=[visit(t,[5350,6250,0,2100,9000*i,min(9000*i+9000,62840)]) for i,t in data]
print('HIGH PASS',sum(n for n,v in out),'leaves, minimum times 10^9 rounded down',min(v for n,v in out)*10**9//1)
