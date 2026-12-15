import numpy as np
from itertools import product
from math import *
L=[1000,987,975,963,951,939]+[837]*5+[650]
a=np.array(L)/1000
h=12
E=np.eye(h)
A=np.roll(E,-2,axis=0)-E
J=np.linalg.pinv(A.T)
def assignments(m):
    from itertools import combinations
    for exc in combinations(range(h-1),m-1):
        split=[-1]+list(exc)+[h-1]
        blocks=[list(range(x+1,y)) for x,y in zip(split,split[1:])]
        for counts in product(*(range(len(g)+1) for g in blocks)):
            edges=[(i, int(j>=c)) for g,c in zip(blocks,counts) for j,i in enumerate(g)]
            yield np.array([E[(i+2+z)%h]-E[i] for i,z in edges]),np.array([z for i,z in edges])
def pen(x,L):
    y=(x/L)**2
    return .5*y*(1+y/12+y*y/20)*L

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
    d=T-5050000
    assert 0<d<T<=28500000
    bill=F-98790000*(F-(up(d,d)+1)//2)//F
    if m==0:
        q=2*PI//12-T if wrong else T
        sy=int(.928*F*sin(q/F))
        assert sy*10<=7*L0[0] and sy>=0
        return sum(np.maximum(100*up(bill,L0)+(100-P)*debit(sy,L0),
                       100*bill+(100-P)*debit(sy,F)))-12*(100-P)*(sy*q//F)
    choices=list(assignments(m))
    B=np.array([v[0] for v in choices],dtype=np.int64)
    f=np.array([v[1] for v in choices],dtype=np.int64)
    D=f*2*pi/12-t
    par=B@np.array([(-1)**i for i in range(h)])*.5
    G=J@B.transpose(0,2,1)
    Q=G.transpose(0,2,1)@G
    sig=p/(1-p)
    result=np.full(len(B),10**13,dtype=np.int64)
    assert np.array_equal(A,np.roll(np.eye(h),-2,axis=0)-np.eye(h))
    def estimate(S):
        x=(S*(par>0)).sum(axis=1);y=(S*(par<0)).sum(axis=1)
        z=np.minimum(x,y)
        S=S*np.where(par>0,(z/np.maximum(x,1e-10))[:,None],np.where(par<0,(z/np.maximum(y,1e-10))[:,None],1))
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
def table():
    for low,high,t in [(0,5,257),(5,10,254),(10,15,250),(15,20,245),(20,30,235),(30,40,208),(40,50,180),(50,60,158),(60,70,126),(70,80,95),(80,90,73)]:
        row=[low,high,t]
        for p in (low,high):
            alt=bound(0,t,p,True)
            for m in (1,2,3,0):row.append(int((max(alt,bound(m,t,p))+99999)//100000))
        print('{'+','.join(map(str,row))+'},',flush=True)
if __name__=='__main__':table()
