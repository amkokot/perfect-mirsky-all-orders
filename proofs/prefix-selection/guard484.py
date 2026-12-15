"""Rank-dependent direction proof for the order-17 (9,10) chamber."""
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
B=3*P/17
ERR=Q(1,10**13)
F=10**11
unit=np.eye(17)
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

@lru_cache(None)
def cycle(n):
    return tuple(range(0,n,2))+tuple(reversed(range(1,n,2)))
@lru_cache(None)
def phase(T):
    # For 0<=T<=17*.78 the nearest period lies in the displayed set.
    assert 0<T<15
    return min(abs(T-2*j*P) for j in range(4))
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

def data(L,caps):
    L=[Q(i,1000) for i in L]
    U=[Q(1)]*16+[Q(72,100)]
    assert all(l<=u for l,u in zip(L,U))
    rows=[]
    def add(d):
        rows.append([floor(F*d.get(j,0)) for j in range(17)])
    for k in range(16):add({k+1:1,k:-1})
    for k in range(9,16):
        cap=Q(caps[k-9],1000)
        for j in range(7):
            z=max(Q(1,100), (L[k+1]*(6-j)+U[k+1]*j)/6)
            add({k:1,k+1:-1-cap/z,0:-cap*(z+cap)})
    box=[(floor(F*l*l),ceil(F*u*u)) for l,u in zip(L,U)]
    return rows,box

def minimum(v,box):
    return sum(int(c)*int(b[c<0]) for c,b in zip(v,box))
def accept(rows,box,prices):
    # A signed residual is minimized directly over the original box.
    z=[0]*17
    for r,p in zip(rows,prices):
        u=max(0,int(round(float(p)*10**12)))
        if u:
            for j in range(17):z[j]+=u*r[j]
    return minimum(z,box)>0
learned={}
def infeasible(base,box,tests):
    rows=base.copy()
    for test,path in tests:
        rows.extend(learned.setdefault((test,path),[form(test,path)])[:10])
    if any(minimum(v,box)>0 for v in rows[len(base):]):return True
    bounds=[(l/F,u/F) for l,u in box]+[(None,None)]
    for _ in range(100):
        M=np.empty((len(rows),18))
        M[:,:17]=np.asarray(rows)/F
        M[:,-1]=1.
        M[:len(base),-1]=0.
        sol=linprog(np.r_[np.zeros(17),-1.],A_ub=M,b_ub=np.zeros(len(rows)),bounds=bounds,
                    method="highs-ds",options={"threads":1,"dual_feasibility_tolerance":1.e-9,
                                              "primal_feasibility_tolerance":1.e-9})
        if not sol.success:return False
        if accept(rows,box,-sol.ineqlin.marginals):return True
        point=sol.x[:17];global X;X=point
        point=np.maximum(point,1.e-7)
        trials=[form(test,path,point) for test,path in tests]
        if all(np.dot(v,point)<=100 for v in trials):
            return False
        rows.extend(trials)
        for item,cut in zip(tests,trials):
            if np.dot(cut,point)>10 and len(learned[item])<10:learned[item].append(cut)
    return False





@lru_cache(None)
def block(test,l,t):
    T=sum(test[0][l:t]);return T,ceil(F*(cosq(phase(T)/(t-l))+ERR))
def trial(seq):
    assert len(seq)==17 and sorted(seq,reverse=True)==seq and -200<=min(seq) and max(seq)<=225
    def target(x):
        return floor(F*((cosq(P/17)-ERR)*(cosq(x)-ERR)+Q(108822 if x>=0 else 111000,1000000)*(sinq(x)-ERR)))
    return tuple(B+Q(x,1000) for x in seq),tuple(target(Q(x,1000)) for x in seq)
def form(test,path,z=None):
    v=list(test[-1])
    for l,t,small in path:
        T,c=block(test,l,t)
        if small:c=ceil(F*(cosq(T/(t-l))+ERR))
        d=None if small or z is None else propose(z[l:t],T)
        for k in range(l,t):v[k]-=c if d is None else d[k-l]
    return v
def options(test,box,base,first,excluded):
    dp=[0];g={}
    for j in range(1,18):
        for i in range(j):
            T,c=block(test,i,j)
            for small in [False,True]:
                if not small and ((first and i==0 and j==17) or j-i<5):continue
                if small:c=ceil(F*(cosq(T/(j-i))+ERR))
                g[i,j,small]=minimum([v-c for v in test[-1][i:j]],box[i:j])
        dp.append(min(dp[i]+g[i,j,k] for i in range(j) for k in [False,True] if (i,j,k) in g))
    def generate(j,r,path):
        if not j:
            if first and excluded and path==((0,16,False),(16,17,True)):return
            if not infeasible(base,box,[(test,path)]):yield test,path
            return
        for i in range(j):
            for k in (False,True):
                if k and path and path[0][2]:continue
                if (i,j,k) in g and dp[i]+g[i,j,k]<=r:
                    yield from generate(i,r-g[i,j,k],((i,j,k),)+path)
    return list(generate(17,0,()))
seqs=[[0]*17,[55]*9+[-61]*8,[36]*17,[50]*9+[5]*8,[53]*9+[5,0,-15,-15,-40,-55,-138,-138],[88]*9+[21,4,-15,-43,-64,-165,-200,-200],[84]*9+[-20,-44,-49,-103,-108,-134,-134,-200]]
seqs.insert(1,[33]*5+[24]*3+[14,9,-4,-7,-28,-28,-56,-59,-78])
seqs.insert(2,[24]*9+[7,-4,-7,-23,-26,-43,-54,-66])


from itertools import product
seqs.extend([[210]*10+[0]*7,[165]*10+[-70]*7,[120]*10+[-150]*7,[75]*10+[-107]*7,[105]*9+[40,-15,-40,-70,-90,-110,-140,-170]])
seqs.extend([[150]*10+[50,20,20,-90,-198,-200,-200],[122]*9+[80,55,13,-15,-50,-85,-100,-150],[82]*9+[55,30,15,0,-10,-20,-50,-60],[180]*10+[95,55,5,-25,-90,-145,-200]])
seqs.extend([[77]*9+[55,-18,-22,-81,-81,-169,-169,-200],[58]*9+[16,-5,-16,-52,-65,-105,-150,-185]])
seqs.extend([[68]*9+[35,26,11,3,-37,-87,-200,-200],[61]*9+[32,12,-2,-18,-37,-80,-150,-200],[97]*9+[65,22,0,-13,-45,-115,-175,-200]])
def attempt(L,caps,z,upper,prices,excluded=False):
 base,box=data([max(x,z) for x in L],caps)
 learned.clear()
 box[-1]=(box[-1][0],F*upper**2//10**6)
 groups=[]
 @lru_cache(None)
 def feasible(a,b):return not infeasible(base,box,[a,b])
 def search(tests,rest):
    if not rest:
        if not infeasible(base,box,tests):return tests
        return 
    for v in rest[0]:
        if all(feasible(v,t) for t in tests):
            trial=tests+[v]
            if len(trial)>2 and infeasible(base,box,trial):continue
            u=search(trial,rest[1:])
            if u:return u
 for k in prices:
    test=trial(seqs[k])
    opt=options(test,box,base,k==0,excluded)
    print(k,len(opt),flush=True)
    groups.append(opt)
    while True:
        progress=False
        for i,g in enumerate(groups):
            good=[u for u in g if all(i==j or any(feasible(u,v) for v in y) for j,y in enumerate(groups))]
            if not good:print(z,upper,'PASS',k);return True
            if len(good)<len(g):progress=True;groups[i]=good
        if not progress:break
    if len(groups)==len(prices):
        t=search([],sorted(groups,key=len))
        if not t:print(z,upper,'PASS2',k);return True
 print(z,upper,[[j-i for i,j,_ in p]for _,p in t]);print(np.sqrt(X))
 return False

for t,target in [(3*P/10-B,108822),(P/9-B,111000)]:
    assert cosq(P/(10 if target==108822 else 9))-ERR>(cosq(P/17)+ERR)*(cosq(t)+ERR)+Q(target,10**6)*(sinq(t)+ERR)
assert P/9 < B-Q(200,1000) and B+Q(225,1000)<P/4
L=[1000,988,976,964,952,940,850,850,850,850]+[0]*7
caps=[300,165,155,160,165,180,1000]
seqs.extend([[67]*9+[-21,-37,-46,-68,-81,-111,-111,-128],[45]*9+[0,-18,-30,-44,-55,-76,-85,-97]])
seqs.extend([[225]*10+[55,40,15,-30,-131,-200,-200],[205]*10+[16,-10,-46,-134,-165,-200,-200]])
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import price81 as w
def flat(low):
    w.guard(17,1,low[:-1],low[-1],'.74','.84',Q(698,1024),Q(364,1024),Q(17,9)-Q(3,2),Q(-17,90),0)
flat(L[:10]+[720]*7)
def exclude():
    base,box=data(L[:10]+[625]*7,caps)
    fine=[865,853,839,825,812,799,789]
    for i,y in enumerate(fine,9):
        tmp=box.copy()
        tmp[i]=(tmp[i][0],y*y*100000)
        assert infeasible(base,tmp,[(trial(seqs[0]),((0,16,False),(16,17,True)))])
    flat([max(x,fine[0]) for x in L[:9]]+fine+[625])
exclude()
assert attempt(L,caps,625,720,[0,3,1,6,8],True)
assert attempt(L,caps,390,625,[0,4,5,6,1,23,24,8,15,20,19,11,14])
assert attempt(L,caps,0,390,[14,15,20,18,6,11,22,25,26])
print("PASS")
