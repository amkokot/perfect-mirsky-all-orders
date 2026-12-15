"""Interlacing rotation with omissions on the order-14 thirteen-cut."""
from fractions import Fraction as Q
assert __debug__
import numpy as np
from itertools import product
from math import *
L=[1000,978,956,936,915,896,877,860,841,824,716,716,450]
a=np.array(L)/1000
h=13
E=np.eye(h)
A=np.roll(E,-6,axis=0)-E
J=np.linalg.pinv(A.T)
def assignments(m):
    from itertools import combinations
    for exc in combinations(range(h-1),m-1):
        split=[-1]+list(exc)+[h-1]
        blocks=[list(range(x+1,y)) for x,y in zip(split,split[1:])]
        for counts in product(*(range(len(g)+1) for g in blocks)):
            edges=[(i, int(j>=c)) for g,c in zip(blocks,counts) for j,i in enumerate(g)]
            yield np.array([E[(i+6+z)%h]-E[i] for i,z in edges]),np.array([z for i,z in edges])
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
    d=T-4600000
    assert 0<d<T<=31500000
    bill=bills[tick]
    if m==0:
        q=2*PI//13-T if wrong else T
        sy=min(int(.865*F*sin(q/F)),L0[0]*7//10)
        assert sy*10<=7*L0[0] and sy>=0
        return sum(np.maximum(100*up(bill,L0)+(100-P)*debit(sy,L0),
                       100*bill+(100-P)*debit(sy,F)))-13*(100-P)*(sy*q//F)
    choices=list(assignments(m))
    B=np.array([v[0] for v in choices],dtype=np.int64)
    f=np.array([v[1] for v in choices],dtype=np.int64)
    D=f*2*pi/13-t

    G=J@B.transpose(0,2,1)
    Q=G.transpose(0,2,1)@G
    sig=p/(1-p)
    result=np.full(len(B),10**13,dtype=np.int64)
    assert np.array_equal(A,np.roll(np.eye(h),-6,axis=0)-np.eye(h))
    def estimate(S):
        U=-.865*sin(t)-sig*np.einsum('ijk,ik->ij',G,S)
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
        dot=(100-P)*((-U[ok]*T)//F).sum(axis=1)+P*((S[ok]*(f[ok]*(2*PI//10)-T))//F).sum(axis=1)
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
for t in range(110,242,2):
    v=Q(t,1000)-P0/13+P0/28
    bills[t]=ceil(F*(1-Q(979089,10**6)*cosq(v)+Q(17801,10**6)*sinq(v)+err))
for x in [450,480]:
 L0[0]=x*100000
 V={}
 for p in list(range(0,81,5))+[78]:
    for t in bills:V[p,t]=max(bound(1,t,p),bound(0,t,p,True))
 for i in range(0,76,5):
    D=244 if i<70 else 270 if i<75 else 281
    j=min(78,i+5)
    if i<25:assert min(max(V[p,t] for p in (i,j))for t in bills)<=560000000
    elif i<75 or x==480:
        assert min(max(V[p,t]-D*p*100000 for p in (i,j))for t in bills)<0
    print(x,i,D)
print('PASS')
