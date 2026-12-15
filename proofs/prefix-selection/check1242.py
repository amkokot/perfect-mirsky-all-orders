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
L=7*P/11;R=9*P/12;B=(L+R)/2
def project(arg):return (978249*cos(arg-B)+18115*sin(arg-B))/10**6
assert project(L)+3*e<cos(P/11) and project(R)+3*e<cos(P/12)
m=[1000,977,955,932,911,890,870,850,827,782,765]
assert sum(m)==9759 and sum(Q(1000,k)for k in m)<Q(1249,100)
for w in (Q(2085,1000)-L,R-Q(2275,1000)):
    assert w>0 and (sin(w)-e)*sum(m)>700
r0=Q(9784,10000)
F=Q(106942,100000)
assert F**2>1+Q(379,1000)**2
endpoints=[(Q(u,1000),Q(l,1000))for u,l in [(765,9827),(847,10775)]]
def envelope(u):return 9827+(u-765)*Q(948,82)
for k,start in [(3,765),(2,801)]:
    slope=1+sum(F**j/r0**p for j in range(1,k+1)for p in range(3))
    assert slope<=Q(948,82)
    assert 1000*(10-3*k)+slope*start<=envelope(start)
def loss(d,q,w):
    if not w:return Q(0)
    T=max(0,dist(d)-e)
    s=min(Q(3,5)*w,T/(Q(21,20)*q))
    return s*(T-Q(21,40)*q*s)
def check(price,x,y,phi):
    alpha,b,c,v,t=[Q(i,10**6)for i in price]
    assert 2085<=1000*alpha<=2275 and 0<b<=1 and 0<c<=1
    assert -7<=v<=9 and -7<=t<=9
    f=[v,t];w=[b,c];z=[x,y];a=[0,phi]
    assert x>0 and y>=0
    E=project(alpha)-1-2*e
    assert E<0
    G=sum(w[i]*z[i]*(project(f[i]-a[i])-2*e)for i in range(2))
    arr=[[w[i]*z[j]*(cos(f[i]-a[j])+e)for j in range(2)]for i in range(2)]
    H=loss(11*alpha,Q(1249,100),Q(765,1000))
    M=[]
    for u,l in endpoints:
        m=[H-arr[0][j]-arr[1][1-j] for j in range(2)]
        for i in range(2):
            for j in range(2):
                k=Q(765,1000)*w[i]
                S=Q(1149,100)+1/k+(1/z[j] if z[j] else 0)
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
data=json.loads(Path(__file__).with_name('cover1242.json').read_text())
assert sorted(i for i,t in data)==list(range(7)) and 62840>20000*P
out=[visit(t,[3190,4900,0,2100,9000*i,min(9000*i+9000,62840)]) for i,t in data]
print('PASS',sum(n for n,v in out),'leaves, minimum times 10^9 rounded down',min(v for n,v in out)*10**9//1)
endpoints=[(Q(847,1000),Q(11))]
data=json.loads(Path(__file__).with_name('high1242.json').read_text())
assert sorted(i for i,t in data)==list(range(7))
out=[visit(t,[3190,4900,0,2100,9000*i,min(9000*i+9000,62840)]) for i,t in data]
print('HIGH PASS',sum(n for n,v in out),'leaves, minimum times 10^9 rounded down',min(v for n,v in out)*10**9//1)
