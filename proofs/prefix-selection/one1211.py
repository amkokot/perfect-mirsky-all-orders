"""One exit under a directed cycle. Positive definiteness by integer elimination."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
from itertools import permutations
import numpy as np
from math import pi,cos
from scipy.optimize import linprog
import warnings
warnings.filterwarnings("ignore",message="Unrecognized options detected.*")
assert __debug__
def run(h,H,T,lo):
    from math import cos
    T=T/1000;lo=[x/1000 for x in lo];result=[]
    L=2*pi/(h-1)-pi/H;R=3*pi/h
    b=pi/H
    D=cos(pi/h); c=cos(b)
    P=np.array(list(permutations(range(h))),dtype=int)[:,:h-1]
    M=np.zeros((len(P),h,h),complex)
    M[:,np.arange(h),np.arange(h)]=D
    M[np.arange(len(P))[:,None],np.arange(1,h),P]-=np.exp(-1j*R)
    # tail input via |x0| <= (|x0|^2/q + q)/2.
    q=.92
    M[:,0,0]-=T/(2*q)
    M=(M+M.transpose(0,2,1).conj())/2
    N=np.zeros((3*h+1,h,h),complex)
    for i in range(h):
        N[i,i,i]=c
        N[i,i,(i+1)%h]=-np.exp(-1j*L)
        N[i+h,i,i]=-1
        N[i+2*h,i,i]=1
    N[-1]=-np.eye(h)
    N=(N+N.transpose(0,2,1).conj())/2
    v=np.r_[np.zeros(h),np.ones(h)*lo[-1]**2,-np.ones(h),sum(x*x for x in lo)]
    def solve(A):
        V=[np.r_[-v,1.]]; B=[-T*q/2]
        for it in range(100):
            sol=linprog(np.r_[np.zeros(len(N)),-1],A_ub=V,b_ub=B,bounds=[(0,4)]*len(N)+[(-4,.003)],method="highs",options={"threads":1})
            assert sol.success
            if sol.x[-1]<-1.e-6:return None
            x=sol.x[:-1]
            E,Y=np.linalg.eigh(A+np.einsum("i,ijk->jk",x,N))
            if E[0]>.00002 and x@v>T*q/2+.00002:return x
            for j in np.nonzero(E<.00004)[0]:
                z=Y[:,j]
                V.append(np.r_[-(z.conj()@N@z).real,1.]);B.append((z.conj()@A@z).real)
        return None
    ids=np.arange(len(P))
    tries=0
    while len(ids):
        row=solve(M[ids[0]])
        if row is None:
            print("miss",len(ids),tries,P[ids[0]]);return
        tries+=1
        Z=M[ids]+np.einsum("i,ijk->jk",row,N)
        paid=np.linalg.eigvalsh(Z)[:,0]>.00001
        assert paid[0]
        result.append([np.rint(row*10**8).astype(int).tolist(),np.where(paid)[0].tolist()]);ids=ids[~paid]
    return result
"""One exit under a directed cycle. Positive definiteness by integer elimination."""
from fractions import Fraction as Q
from math import factorial
from itertools import permutations
from functools import lru_cache
import sys
import json
from pathlib import Path
assert __debug__
P=Q(3141592653589793,10**15)
F=10**11
W=10**8
@lru_cache(None)
def cos(v):
    t=((v+1)%2-1)*P
    return sum((-1)**i*t**(2*i)/factorial(2*i)for i in range(16))
def bound(v):return round(F*cos(v))
def certify(A,B):
    den=1
    n=len(A)
    for k in range(n):
        diag=A[k][k]
        assert diag>0 and B[k][k]==0
        for i in range(k+1,n):
            x=A[k][i];y=B[k][i]
            for j in range(i,n):
                z=A[k][j];t=B[k][j]
                a,ra=divmod(diag*A[i][j]-x*z-y*t,den)
                b,rb=divmod(diag*B[i][j]-x*t+y*z,den)
                assert ra==rb==0
                A[i][j]=a;B[i][j]=b
        den=diag
def parts(n,k=1):
    if not n:yield []
    for j in range(k,n+1):
        for p in parts(n-j,j):yield [j]+p
def check(row,lo,h,H,T,pats):
    c=Q(1,H);R=Q(3,h);L=Q(2,h-1)-c
    assert len(row)==3*h+1 and all(type(x)==int and 0<=x<=5*W for x in row)
    v=[Q(0)]*h+[lo[-1]**2]*h+[-1]*h+[sum(x*x for x in lo)]
    q=Q(92,100)
    assert sum(x*y for x,y in zip(row,v))>W*T*q/2
    # Matrices scaled by 2 W F, with 10^-7 diagonal reserve.
    a=[[0]*h for _ in range(h)]
    b=[[0]*h for _ in range(h)]
    def edge(A,B,i,j,w,v):
        x=-w*bound(v);y=w*bound(Q(1,2)-v)
        if i>j:i,j,y=j,i,-y
        if i==j:A[i][i]+=2*x;return
        A[i][j]+=x;B[i][j]+=y
    for i in range(h):
        a[i][i]=2*(W*bound(Q(1,h))+row[i]*bound(c)+F*(-row[h+i]+row[2*h+i]-row[-1])-W*(F//10**7))
        edge(a,b,i,(i+1)%h,row[i],L)
    a[0][0]-=round(F*W*T/q)
    for p in pats:
        A=[r[:]for r in a];B=[r[:]for r in b]
        for i,j in enumerate(p,1):edge(A,B,i,j,W,R)
        certify(A,B)
def verify(h,H,T,lo,price):
    assert H%(h-1)==0 and len(lo)==h
    lo=[Q(x,1000)for x in lo]
    z=lo[-1];T=Q(T,1000)
    L=Q(2,h-1)-Q(1,H)
    R=Q(3,h)
    err=Q(1,10**11)
    assert T<(cos(Q(1,H))-err)*z
    assert 2*z*(z-T)>h*(1-cos(Q(1,h))+err)
    for k in range(1,h):
        for i in range(k):
            dist=abs((Q(2*i,k)-L+1)%2-1)
            assert dist>=Q(1,H)
    for p in parts(h):
        score=0
        for k in p:
            dist=min(abs((Q(2*i,k)-R+1)%2-1)for i in range(k))
            if dist==Q(1,h):continue
            u=cos(dist)-cos(Q(1,h))+2*err
            score+=max(k*u,u*sum(x*x for x in lo[-k:]))
        assert score<=0,(h,p)
    pats=list(permutations(range(h)))
    n=0
    for row,indices in price:
        assert indices==sorted(set(indices)) and indices[0]>=0 and indices[-1]<len(pats)
        check(row,lo,h,H,T,[pats[i][:-1]for i in indices])
        gone=set(indices)
        pats=[p for i,p in enumerate(pats)if i not in gone]
        n+=len(gone)
    assert not pats and n==factorial(h)
    print("PASS",h,H,T,len(price),n)
examples=[
    (8,7,380,[1000,977,954,932,910,889,868,781]),
    (7,12,340,[1000,978,956,934,913,892,861]),
    (7,6,200,[1000,964,930,897,865,834,722]),
    (6,10,200,[1000,965,931,898,866,823])]

if __name__=="__main__":
    out=[]
    for args in examples:
        r=run(*args)
        verify(*args,r)
        out.append(r)
