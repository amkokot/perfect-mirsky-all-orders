"""Verify the cyclic quadratic prices using rational arithmetic only."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from pathlib import Path
import json
assert __debug__
P=Q(3141592653589793,10**15)
@lru_cache(None)
def cos(t):
    x=((t+1)%2-1)*P
    y=sum((-1)**k*x**(2*k)/factorial(2*k)for k in range(16))
    return Q(round(10**15*y),10**15)
def unit(t):return (cos(t),cos(Q(1,2)-t))
def real(a):return (Q(a),Q(0))
def cj(x):return x[0],-x[1]
def plus(x,y):return x[0]+y[0],x[1]+y[1]
def minus(x,y):return x[0]-y[0],x[1]-y[1]
def times(x,y):return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def scale(x,u):return x[0]*u,x[1]*u
def quot(x,y):
    norm=y[0]**2+y[1]**2
    assert norm>Q(1,2)
    return scale(times(x,cj(y)),1/norm)
def positive(M,ids):
    # Upper triangle. Reserve 10^-5 on the diagonal.
    S=10**12
    a=[[round(M[i][j][0]*S)-int(i==j)*(S//10**5)for j in ids]for i in ids]
    b=[[round(M[i][j][1]*S)for j in ids]for i in ids]
    n=len(ids)
    den=1
    for k in range(n):
        diag=a[k][k]
        assert diag>0 and b[k][k]==0,(k,diag,b[k][k])
        for i in range(k+1,n):
            x=a[k][i];y=b[k][i]
            for j in range(i,n):
                z=a[k][j];t=b[k][j]
                a[i][j],r=divmod(diag*a[i][j]-x*z-y*t,den)
                b[i][j],s=divmod(diag*b[i][j]-x*t+y*z,den)
                assert r==s==0
        den=diag

def verify(h,H,T,ell,nums):
    r,b=Q(1,h),Q(1,H)
    L=Q(2,h-1)-b;R=3*r
    D,c=cos(r),cos(b)
    f=[1000]
    t,s=((9770,9009) if h==8 else (9780,9659)if H==12 else
         (9648,8660)if H==6 else (9650,9510)if H==10 else (9420,8090))
    assert h-1 in [5,6,7] and H in [h-1,2*(h-1)]
    for j in range(1,h):f.append(f[-1]*(t if j<h-1 else s)//10000)
    z=Q(f[-1],1000);T=Q(T,1000);ell=Q(1000,ell)
    assert T<(c-Q(1,10**12))*z and sum(x*x for x in f)>=10**6*h*ell
    assert all(type(v)==int and abs(v)<=3*10**8 for v in nums)
    it=iter(nums)
    def get(pos=True):
        a=Q(next(it),10**8)
        if pos:assert a>=0
        return a
    I=list(range(h));other=[i for i in I if i!=1]
    p=[get()if i!=1 else Q(1)for i in I]
    q=[get()if i!=1 else Q(0)for i in I]
    w=[plus(scale(unit(-R),p[i]),scale(unit(-L),q[i]))for i in I]
    def zero():return [[real(0) for i in I]for j in I]
    A=zero();B=zero()
    for i in I:
        a=get(False);A[i][i]=real(a);B[i][i]=real(D*p[i]+c*q[i]-a)
    for i in other:
        for j in other:
            if i>=j:continue
            for k in (0,1):
                for M in (A,B):
                    v=get(False)
                    M[i][j]=plus(M[i][j],(Q(0),v)if k else real(v))
                    M[j][i]=cj(M[i][j])
    def U(k):return unit(2*k*r)
    def E(l,i,j):
        return scale(plus(times(w[i],U(l*j)),times(cj(w[j]),U(-l*i))),Q(1,2))
    for i in other:
        a,b=U(1-i),U(2*(1-i))
        B[i][1]=quot(minus(E(2,i,1),E(1,i,1)),minus(b,a))
        A[i][1]=minus(E(1,i,1),times(a,B[i][1]))
        for M in (A,B):M[1][i]=cj(M[i][1])
    if h%2:
        k=(h+1)//2
        assert q[k]==0
        for i in other:
            if i==k:continue
            A[i][k]=minus(E(2,i,k),times(U(2*(k-i)),B[i][k]))
            A[k][i]=cj(A[i][k])
    data={}
    for l in range(h+2):
        if l not in (1,2):
            data[l]=([get()for _ in I],[(get(),get())for _ in I],get())
    beta,tau=get(),get(False)
    assert next(it,None) is None
    for l in range(h+2):
        M=zero()
        for i in I:
            for j in I:
                if l==h:M[i][j]=B[i][j]
                elif l==h+1:M[i][j]=A[i][j]
                else:M[i][j]=minus(plus(A[i][j],times(U(l*(j-i)),B[i][j])),E(l,i,j))
        if l in (1,2):
            ids=[j for j in other if not(l==2 and h%2 and j==(h+1)//2)]
            positive(M,ids)
            continue
        a,box,v=data[l]
        constant=ell*v+sum(lo*z*z-hi for lo,hi in box)
        if l==h:constant-=tau
        if l==h+1:constant+=tau-beta*T*T
        assert constant>Q(1,10**5)
        for i in I:
            for j in I:
                # The directed row is c |x_u|^2 - Re(exp(-i L) conj(x_u) x_(u+1)).
                coef=minus(real(c),scale(plus(unit(2*r*j-L),unit(L-2*r*i)),Q(1,2)))
                for u,(lo,hi) in enumerate(box):
                    price=plus(scale(coef,a[u]),real(hi-lo))
                    M[i][j]=plus(M[i][j],times(U(u*(j-i)),price))
                if i==j:M[i][j]=minus(M[i][j],real(v))
        if l==h+1:
            for i in I:M[i].append(scale(w[i],Q(-1,2)))
            M.append([cj(M[i][-1])for i in I]+[real(beta)])
        positive(M,list(range(len(M))))
    print("PASS",h,H,f,T,h+2)
rows=json.loads(Path(__file__).with_name("prices1216.json").read_text())
assert len(rows)==5
for pars,row in zip([(6,5,100,1390),(6,10,270,1193),(7,6,300,1259),(7,12,420,1146),(8,7,430,1192)],rows):
    verify(*pars,row)
