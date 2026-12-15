"""Coupled lifts for (2,13) at order 14. Use NumPy with assertions."""
from fractions import Fraction as Q
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))

assert __debug__
import numpy as np
from itertools import product
from math import *
L=[1000,978,956,936,915,896,877,860,841,824,716,716]

h=12
E=np.eye(h)
A=np.roll(E,6,axis=0)-E
J=np.linalg.pinv(A.T)
def assignments(m):
    from itertools import combinations
    for exc in combinations(range(h-1),m-1):
        split=[-1]+list(exc)+[h-1]
        blocks=[list(range(x+1,y)) for x,y in zip(split,split[1:])]
        for counts in product(*(range(len(g)+1) for g in blocks)):
            edges=[(i, int(j>=c)) for g,c in zip(blocks,counts) for j,i in enumerate(g)]
            yield np.array([E[i-6+z]-E[i] for i,z in edges]),np.array([z for i,z in edges])
# All numerical linear algebra proposes slopes only.
F=10**8
PI=314159265
L0=np.array(L[::-1],dtype=np.int64)*(F//1000)
def up(x,y):
    return (x*y+F-1)//F
def debit(s,r):
    u=(s*F+r-1)//r
    y=up(u,u)
    return (up(up(s,u),F+(y+11)//12+(up(y,y)+19)//20)+1)//2
def bound(m,tick,P,wrong=False):
    # integer P in percent, tick in thousandths
    t=tick/1000
    p=P/100
    T=tick*100000
    d=T-7240000
    assert 0<d<T<=28500000
    bill=bills[tick]
    # {250:2800000,237:2590000,212:2220000,195:2035000,170:1815000,150:1675000,130:1580000}[tick]
    if m==0:
        q=2*PI//12-T if wrong else T
        sy=min(int(.91*F*sin(q/F)),L0[0]*7//10)
        assert sy*10<=7*L0[0] and sy>=0
        return sum(np.maximum(100*up(bill,L0)+(100-P)*debit(sy,L0),
                       100*bill+(100-P)*debit(sy,F)))-12*(100-P)*(sy*q//F)
    choices=list(assignments(m))
    B=np.array([v[0] for v in choices],dtype=np.int64)
    f=np.array([v[1] for v in choices],dtype=np.int64)
    D=f*2*pi/12-t
    par=B@np.eye(6)[np.arange(12)%6]
    G=J@B.transpose(0,2,1)
    Q=G.transpose(0,2,1)@G
    sig=p/(1-p)
    result=np.full(len(B),10**13,dtype=np.int64)
    assert np.array_equal(A,np.roll(np.eye(h),6,axis=0)-np.eye(h))
    def estimate(S):
        H=np.where(f[:,:,None],np.maximum(-par,0),0)
        high=np.einsum('ij,ijk->ik',S,H)
        factor=high.min(axis=1)[:,None]/np.maximum(high,1e-10)
        S=S*np.where(f,np.einsum('ijk,ik->ij',H,factor),1)
        U=-.925*sin(t)-sig*np.einsum('ijk,ik->ij',G,S)
        if not (np.all(abs(U)<5) and np.all(abs(S)<5)):raise ValueError()
        U=np.rint(U*F).astype(np.int64)
        S=np.rint(S*F).astype(np.int64)
        assert np.all(S*(2*f-1)>=0)
        both=np.sort(abs(U),axis=1)[:,::-1]
        one=np.pad(np.sort(abs(S),axis=1)[:,::-1],((0,0),(0,m)))
        ok=np.maximum(one[:,0],both[:,0])*10<=7*L0[0]
        if not ok.any():return
        def price(l):
           return 100*up(bill,l)+(100-P)*debit(both[ok],l)+P*debit(one[ok],l)
        res=(100-P)*(U[ok]@A.astype(np.int64))+P*np.einsum('ij,ijk->ik',S[ok],B[ok])
        dot=(100-P)*((-U[ok]*T)//F).sum(axis=1)+P*((S[ok]*(f[ok]*(2*PI//12)-T))//F).sum(axis=1)
        cost=np.maximum(price(L0),price(F)).sum(axis=1)-dot+7*abs(res).sum(axis=1)
        result[ok]=np.minimum(result[ok],cost)
    for weight in [.3,0.6,1,1.5,2]:
        X=np.linalg.solve(np.eye(h-m)+weight*sig*Q,D[...,None]).squeeze(-1)
        X=np.where(X*D>0,X,0)
        for c in [.3,.5,.72,.825,.905]:estimate(X*c)
    # zero is always a valid partial slope
    estimate(D*0)
    return max(result)


P0=Q(3141592653589793,10**15)
def cosq(x):
    assert abs(x)<1
    return sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(10))
def sinq(x):
    assert abs(x)<1
    return sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(10))
err=Q(1,10**13)

bills={}
for t in range(130,225,2):
    v=Q(t,1000)-P0/28
    bills[t]=ceil(F*(1-Q(979089,10**6)*cosq(v)-Q(17801,10**6)*sinq(v)+err))
V={}
for p in range(0,96,5):
 for t in bills:
    wrong=bound(0,t,p,True)
    V[p,t]=max(bound(1,t,p),wrong),max(bound(0,t,p),wrong)
for i in range(0,95,5):
    intervals=[(p,t) for t in bills for p in (i,i+5)]
    # probability threshold
    D=next((d for d,p in [(211,40),(216,50),(225,60),(231,65),(237,70),(244,75),(251,80),(258,85),(264,95)] if i<p),264)
    def score(p,t):
        u,v=V[p,t]
        return max(u-p*D*100000,v-2*p*D*100000)
    def price(p,t,z,l,h,b,s):
        u,v=V[p,t]
        return max(100*u-z*l*p*100000,100*v-z*h*p*100000)-(100-z)*(100*b+s*p)*100000
    def trial(z,l,h,b,s):
        return min((max(price(p,t,z,l,h,b,s) for p in (i,i+5)),t) for t in bills)
    if i>=20:
        assert min(max(score(p,t) for p in (i,i+5)) for t in bills)<0
    assert trial(0,0,0,35,250)[0]<=0
    if i>=60:
        assert min(trial(z,228,228+511,-76,355)for z in range(0,61,2))[0]<=0
    print(i,D)
assert 12*208*100<=264*10*95
print('PASS')
