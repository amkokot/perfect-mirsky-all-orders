"""Proof check for the (9,10) at order 18. Only proposals use floating point."""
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
B=3*P/18
ERR=Q(1,10**13)
F=10**11
unit=np.eye(18)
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
    assert 0<Z<=Y and 4*Y<P
    assert h>=9 and y>=-w>=0
    def target(x):
        return floor(F*((cosq(P/18)-ERR)*(cosq(x)-ERR)+Q(126346,1000000)*(sinq(x)-ERR)))
    return h,Y,Z,tuple([target(y)]*h+[target(w)]*(18-h))
def fresh(h,y,w):return price(h,B+Q(y,1000),B-Q(w,1000))
def paths(h,l=0):
    if l==18:
        yield ()
    for t in range(l+1,19):
        if 1<t-l<=4 and not l<h<t:
            continue
        for others in paths(h,t):
            yield ((l,t),)+others

@lru_cache(None)
def cycle(n):
    return tuple(range(0,n,2))+tuple(reversed(range(1,n,2)))
@lru_cache(None)
def phase(T):
    # For 0<=T<=18*.68 the nearest period lies in the displayed set.
    assert 0<T<15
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

def data(L,caps):
    L=[Q(i,1000) for i in L]
    U=[Q(1)]*17+[Q(82,100)]
    assert all(l<=u for l,u in zip(L,U))
    rows=[]
    def add(d):
        rows.append([floor(F*d.get(j,0)) for j in range(18)])
    for k in range(17):add({k+1:1,k:-1})
    for k in range(9,17):
        cap=Q(caps[k-9],1000)
        for j in range(4):
            z=max(Q(1,100), (L[k+1]*(3-j)+U[k+1]*j)/3)
            add({k:1,k+1:-1-cap/z,0:-cap*(z+cap)})
    box=[(floor(F*l*l),ceil(F*u*u)) for l,u in zip(L,U)]
    return rows,box

def minimum(v,box):
    return sum(int(c)*int(b[c<0]) for c,b in zip(v,box))
def accept(rows,box,prices):
    # A signed residual is minimized directly over the original box.
    z=[0]*18
    for r,p in zip(rows,prices):
        u=max(0,int(round(float(p)*10**12)))
        if u:
            for j in range(18):z[j]+=u*r[j]
    return minimum(z,box)>0
def infeasible(base,box,tests):
    rows=base.copy()
    for test,path in tests:
        rows.append(form(test,path))
    if any(minimum(v,box)>0 for v in rows[len(base):]):return True
    bounds=[(l/F,u/F) for l,u in box]+[(None,None)]
    for _ in range(100):
        M=np.empty((len(rows),19))
        M[:,:18]=np.asarray(rows)/F
        M[:,-1]=1.
        M[:len(base),-1]=0.
        sol=linprog(np.r_[np.zeros(18),-1.],A_ub=M,b_ub=np.zeros(len(rows)),bounds=bounds,
                    method="highs-ds",options={"threads":1,"dual_feasibility_tolerance":1.e-9,
                                              "primal_feasibility_tolerance":1.e-9})
        if not sol.success:return False
        if accept(rows,box,-sol.ineqlin.marginals):return True
        point=sol.x[:18]
        point=np.maximum(point,1.e-7)
        trials=[form(test,path,point) for test,path in tests]
        if all(np.dot(v,point)<=100 for v in trials):
            return False
        rows.extend(trials)
    return False




L=[1000,992,985,977,970,963,956,948,890,890,630,520,430,350,280,210,120,0]
caps=[260,100,100,100,105,115,130,165]
def sat(Lx,tests):
 base,box=data(Lx,caps)
 groups=[]
 for par in tests:
  test=fresh(*par)
  opts=[(test,p) for p in paths(test[0]) if not (par[1]==par[2]==0 and p in (((0,18),),((0,9),(9,18)))) and not infeasible(base,box,[(test,p)])]
  print(par,len(opts),flush=True)
  groups.append(opts)
 @lru_cache(None)
 def feasible(a,b):return not infeasible(base,box,[a,b])
 while True:
  progress=False
  for i,g in enumerate(groups):
   keep=[u for u in g if all(i==j or any(feasible(u,v) for v in h) for j,h in enumerate(groups))]
   if not keep:return True
   if len(keep)<len(g):progress=True;groups[i]=keep
  if not progress:return False
tests=[(10,0,0),(10,100,55),(10,150,80),(9,45,45),(10,50,20),(9,80,0)]
t=3*P/10-B
assert cosq(P/10)-ERR>(cosq(P/18)+ERR)*(cosq(t)+ERR)+Q(126346,10**6)*(sinq(t)+ERR)
assert all(h>=9 and 0<=w<=y and Q(y,1000)<t for h,y,w in tests)
assert sat(L,tests)
print("PASS")