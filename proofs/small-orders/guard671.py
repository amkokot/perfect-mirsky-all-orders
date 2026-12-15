"""Two broken labels at the 14-cut in the order-16 (7,10) chamber."""
from fractions import Fraction as Q
assert __debug__
import numpy as np
from itertools import product
from math import *
L=[1000,988,976,964,952,940,928,825,825,825,695,575,505,440]
a=np.array(L)/1000
h=14
E=np.eye(h)
A=np.roll(E,-4,axis=0)-E
J=np.linalg.pinv(A.T)
def assignments(m):
    from itertools import combinations
    for exc in combinations(range(h-1),m-1):
        split=[-1]+list(exc)+[h-1]
        blocks=[list(range(x+1,y)) for x,y in zip(split,split[1:])]
        for counts in product(*(range(len(g)+1) for g in blocks)):
            edges=[(i, int(j>=c)) for g,c in zip(blocks,counts) for j,i in enumerate(g)]
            yield np.array([E[(i+4+z)%h]-E[i] for i,z in edges]),np.array([z for i,z in edges])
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
    assert 0<d<T<=28500000
    bill=bills[tick]
    if m==0:
        q=2*PI//14-T if wrong else T
        sy=min(int(.808*F*sin(q/F)),L0[0]*7//10)
        assert sy*10<=7*L0[0] and sy>=0
        return sum(np.maximum(100*up(bill,L0)+(100-P)*debit(sy,L0),
                       100*bill+(100-P)*debit(sy,F)))-14*(100-P)*(sy*q//F)
    choices=list(assignments(m))
    B=np.array([v[0] for v in choices],dtype=np.int64)
    f=np.array([v[1] for v in choices],dtype=np.int64)
    D=f*2*pi/14-t
    par=B@np.eye(2)[np.arange(14)%2]
    G=J@B.transpose(0,2,1)
    Q=G.transpose(0,2,1)@G
    sig=p/(1-p)
    result=np.full(len(B),10**13,dtype=np.int64)
    assert np.array_equal(A,np.roll(np.eye(h),-4,axis=0)-np.eye(h))
    def estimate(S):
        H=np.where(f[:,:,None],np.maximum(-par,0),0)
        high=np.einsum('ij,ijk->ik',S,H)
        factor=high.min(axis=1)[:,None]/np.maximum(high,1e-10)
        S=S*np.where(f,np.einsum('ijk,ik->ij',H,factor),1)
        U=-.808*sin(t)-sig*np.einsum('ijk,ik->ij',G,S)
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
        dot=(100-P)*((-U[ok]*T)//F).sum(axis=1)+P*((S[ok]*(f[ok]*(2*PI//14)-T))//F).sum(axis=1)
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
    return Q(floor(10**14*sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(10))),10**14)
err=Q(1,10**13)
delta=Q(58,1000)
assert 2*(P0+err)*655/(70*1024)<delta
b=P0/14
bands=[(213,0,10),(213,10,20),(200,20,25),(190,25,30),(170,30,40),(145,40,50),(125,50,60),(100,60,80)]
bills={t:ceil(F*(1-(cosq(b)-err)*(cosq(Q(t,1000)-delta)-err)/(cosq(b-delta)+err))) for t,_,_ in bands}
for l0,*prices in [[390,475,415,362],[440,455,387,329],[490,444,364,304],[540,439,350,282],[590,439,330,256],[640,439,319,232]]:
 L0=np.array([max(i,l0) for i in L[:-1]+[l0]][::-1],dtype=np.int64)*(F//1000)
 vals=[(80,15400),(100,15400)]
 for t,p,q in bands:
    for p in (p,q):
        c=max(bound(1,t,p),bound(2,t,p),bound(0,t,p,True))
        vals.append((p,(c+99999)//100000))
 got=[max(yy-xx*b for xx,yy in vals) for b in [140,160,180]]
 print(l0,got)
 assert all(u<=10*v for u,v in zip(got,prices))
print("PASS")
