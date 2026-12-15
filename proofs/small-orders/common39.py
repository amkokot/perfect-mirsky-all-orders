"""Proof check for the final 21 chamber. Only proposals use floating point."""
import os
for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"
import hashlib
import warnings
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, pi, sin, remainder
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, brentq, OptimizeWarning

assert __debug__
warnings.filterwarnings("ignore",message="Unrecognized options.*",category=OptimizeWarning)
P=Q(3141592653589793,10**15)
B=P/7
ERR=Q(1,10**13)
F=10**11
unit=np.eye(21)
def floor(x):
    return int(x//1)
def ceil(x):
    return -floor(-x)
@lru_cache(None)
def cosq(x):
    assert abs(x)<4
    return Q(floor(10**14*sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(16))),10**14)
def sinq(x):
    assert abs(x)<1
    return sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(9))

def price(h,Y,Z):
    y,w=Y-B,Z-B
    assert 0<Z<Y and 5*Y<P
    assert h*(sinq(y)-ERR)+(21-h)*(sinq(w)-ERR)>0 and y>0>w
    def target(x):
        return floor(F*((cosq(P/21)-ERR)*(cosq(x)-ERR)+Q(96,1000)*(sinq(x)-ERR)))
    return h,Y,Z,tuple([target(y)]*h+[target(w)]*(21-h))
A=price(11,B+Q(3,100),B-Q(33,1000))
D=price(11,B+Q(4,100),B-Q(2,100))
E=price(12,Q(532,1000),Q(37,100))
G=price(12,Q(55,100),Q(37,100))
def paths(h,l=0):
    if l==21:
        yield ()
    for t in range(l+1,22):
        if 1<t-l<=5 and not l<h<t:
            continue
        for others in paths(h,t):
            yield ((l,t),)+others

@lru_cache(None)
def cycle(n):
    return tuple(range(0,n,2))+tuple(reversed(range(1,n,2)))
@lru_cache(None)
def phase(T):
    # For 0<=T<=21*.55 the nearest period lies in the displayed set.
    assert 0<T<12
    return min(abs(T-2*j*P) for j in range(4))
@lru_cache(None)
def block(test,l,t):
    h,Y,Z,_=test
    n=t-l
    count=max(0,min(h,t)-l)
    T=count*Y+(n-count)*Z
    return T,ceil(F*(cosq(phase(T)/n)+ERR))

# Positive definiteness of diag(d/F) minus the Hermitian cyclic score.
def positive(d,T):
    n=len(d)
    R=ceil(F*(cosq(phase(T))+ERR))
    if n==1:return d[0]>R
    a=[2*int(d[k]) for k in cycle(n)]
    x,y=0,1
    for k,v in enumerate(a):
        x,y=y,v*y-F*F*x
        if k+1<n and y<=0:return False
    s,t=0,1
    for v in a[1:-1]:
        s,t=t,v*t-F*F*s
    return y-F*F*t-2*R*F**(n-1)>0

def propose(z,T):
    n=len(z)
    p=np.asarray(cycle(n))
    w=np.sqrt(z[p]*np.roll(z[p],1))
    v=abs(remainder(float(T),2*pi))
    k=np.argmin(w)
    def f(x):
        a=np.arcsin(np.minimum(1,sin(x)*(w[k]/w)))
        a[k]=x
        return float(a.sum())-v
    top=pi-1.e-9
    x=brentq(f,0.,top) if f(top)>0 else pi
    a=np.sqrt(np.maximum(0,(w-w[k]*sin(x))*(w+w[k]*sin(x))))
    a[k]=w[k]*np.cos(x)
    out=np.empty(n)
    out[p]=(a+np.roll(a,-1))/(2*z[p])
    dd=[int(round(F*q)) for q in out]
    for shift in (3,30,300,3000,30000,300000):
        d=[q+shift for q in dd]
        if positive(d,T):return d
    return None

def form(test,path,z=None):
    v=list(test[-1])
    for l,t in path:
        T,c=block(test,l,t)
        d=None if z is None or t==l+1 else propose(z[l:t],T)
        for k in range(l,t):v[k]-=c if d is None else d[k-l]
    return v

def data(row):
    lo,hi,*items=row
    assert len(items)==30
    L=[Q(i,1000) for i in items[:21]]
    assert min(L)>0 and L[0]==1 and L[11]>=Q(89,100)
    U=[Q(1)]*20+[Q(7,10)]
    gap=Q([0,600,800,900,1000,1100,1200,1300,1400,1500,1600,1700,1800,1900,2000,2200,2400][lo],12000)
    for k in range(12,21):U[k]=min(U[k],1-gap)
    assert all(l<=u for l,u in zip(L,U))
    rows=[]
    def add(d):
        rows.append([floor(F*d.get(j,0)) for j in range(21)])
    for k in range(20):add({k+1:1,k:-1})
    for k in range(11,20):
        cap=Q(items[21+k-11],1000)
        for j in range(4):
            z=(L[k+1]*(3-j)+U[k+1]*j)/3
            add({k:1,k+1:-1-cap/z,0:-cap*(z+cap)})
    q=2*gap/(L[12]+U[12])
    add({12:1+q,11:-1,0:-gap**2-q*L[12]*U[12]})
    box=[(floor(F*l*l),ceil(F*u*u)) for l,u in zip(L,U)]
    return rows,box

def minimum(v,box):
    return sum(int(c)*int(b[c<0]) for c,b in zip(v,box))
def accept(rows,box,prices):
    # A signed residual is minimized directly over the original box.
    z=[0]*21
    for r,p in zip(rows,prices):
        u=max(0,int(round(float(p)*10**12)))
        if u:
            for j in range(21):z[j]+=u*r[j]
    return minimum(z,box)>0
def infeasible(base,box,tests):
    rows=base.copy()
    for test,path in tests:
        rows.append(form(test,path))
    if any(minimum(v,box)>0 for v in rows[len(base):]):return True
    bounds=[(l/F,u/F) for l,u in box]+[(None,None)]
    for _ in range(100):
        M=np.empty((len(rows),22))
        M[:,:21]=np.asarray(rows)/F
        M[:,-1]=1.
        M[:len(base),-1]=0.
        sol=linprog(np.r_[np.zeros(21),-1.],A_ub=M,b_ub=np.zeros(len(rows)),bounds=bounds,
                    method="highs-ds",options={"threads":1,"dual_feasibility_tolerance":1.e-9,
                                              "primal_feasibility_tolerance":1.e-9})
        if not sol.success:return False
        if accept(rows,box,-sol.ineqlin.marginals):return True
        point=sol.x[:21]
        if np.min(point)<=0:return False
        trials=[form(test,path,point) for test,path in tests]
        if all(np.dot(v,point)<=100 for v in trials):return False
        rows.extend(trials)
    return False

def run(row):
    base,box=data(row)
    todo=[[]]
    print('bands',*row[:2],flush=True)
    for idx,test in enumerate((D,A,E,G)):
        choices=[(test,path) for path in paths(test[0]) if not infeasible(base,box,[(test,path)])]
        new=[[q] for q in choices] if idx==0 else [
            prev+[q] for prev in todo for q in choices if not infeasible(base,box,prev+[q])]
        todo=new
        print('step',idx,len(choices),len(todo),flush=True)
        if not todo:return True
    for path in todo[:4]:print('miss',[[e for e in p if e[1]-e[0]>1] for _,p in path])
    return False

if __name__=="__main__":
    src=Path(__file__).with_name("profile-boxes.txt")
    assert hashlib.sha256(src.read_bytes()).hexdigest()=="e2434d1289b7d04849c489f8aaf7068babf0c3be3cf0dd1fa02dbe23c1acc2ca"
    rows=[list(map(int,l.split())) for l in src.read_text().splitlines()]
    assert [r[:2] for r in rows]==[[0,4],[5,9],[10,13],[14,15],[16,16]]
    done=[run(row) for row in rows]
    assert all(done)
    print("All exported profile boxes excluded.")
