"""Rank-dependent direction proof for the order-15 (8,9) chamber. Exploratory until all required domains pass."""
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
B=3*P/15
ERR=Q(1,10**13)
F=10**11
unit=np.eye(15)
def floor(x):
    return int(x//1)
def ceil(x):
    return -floor(-x)
@lru_cache(None)
def cosq(x):
    assert abs(x)<4
    return Q(floor(10**14*sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(16))),10**14)
def sinq(x):
    assert abs(x)<1.1
    return sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(9))

@lru_cache(None)
def cycle(n):
    return tuple(range(0,n,2))+tuple(reversed(range(1,n,2)))
@lru_cache(None)
def phase(T):
    # For 0<=T<=15*1.047 the nearest period lies in the displayed set.
    assert 0<T<16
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
    U=[Q(1)]*14+[Q(74,100)]
    assert all(l<=u for l,u in zip(L,U))
    rows=[]
    def add(d):
        rows.append([floor(F*d.get(j,0)) for j in range(15)])
    for k in range(14):add({k+1:1,k:-1})
    for k in range(8,14):
        cap=Q(caps[k-8],1000)
        for j in range(7):
            z=max(Q(1,100), (L[k+1]*(6-j)+U[k+1]*j)/6)
            add({k:1,k+1:-1-cap/z,0:-cap*(z+cap)})
    # g_9>=.200 with a_9>=.820 gives X_9-X_10>=.288.
    add({0:Q(288,1000),8:-1,9:1})
    U[9:]=[Q(8,10)]*6
    box=[(floor(F*l*l),ceil(F*u*u)) for l,u in zip(L,U)]
    return rows,box

def minimum(v,box):
    return sum(int(c)*int(b[c<0]) for c,b in zip(v,box))
def accept(rows,box,prices,owners):
    global core
    core=set()
    assert len(rows)==len(prices)==len(owners)
    # A signed residual is minimized directly over the original box.
    z=[0]*15
    for r,p,item in zip(rows,prices,owners):
        u=max(0,int(round(float(p)*10**12)))
        if u:
            if item is not None:core.add(item)
            for j in range(15):z[j]+=u*r[j]
    return minimum(z,box)>0
learned={}
def infeasible(base,box,tests):
    global X;X=np.ones(15)
    global core
    rows=base.copy()
    owners=[None]*len(rows)
    for item in tests:
        if item not in learned:learned[item]=[form(*item)]
        v=learned[item][:20]
        rows.extend(v)
        owners.extend([item]*len(v))
    for k in range(len(base),len(rows)):
        if minimum(rows[k],box)>0:
            core={owners[k]}
            return True
    bounds=[(l/F,u/F) for l,u in box]+[(None,None)]
    for _ in range(100):
        M=np.empty((len(rows),16))
        M[:,:15]=np.asarray(rows)/F
        M[:,-1]=1.
        M[:len(base),-1]=0.
        sol=linprog(np.r_[np.zeros(15),-1.],A_ub=M,b_ub=np.zeros(len(rows)),bounds=bounds,
                    method="highs-ds",options={"threads":1,"dual_feasibility_tolerance":1.e-9,
                                              "primal_feasibility_tolerance":1.e-9})
        if not sol.success:return False
        if accept(rows,box,-sol.ineqlin.marginals,owners):return True
        point=sol.x[:15];X=point
        point=np.maximum(point,1.e-7)
        trials=[form(test,path,point) for test,path in tests]
        if all(np.dot(v,point)<=100 for v in trials):
            return False
        rows.extend(trials)
        owners.extend(tests)
        for item,cut in zip(tests,trials):
            if np.dot(cut,point)>10 and len(learned[item])<20:learned[item].append(cut)
    return False





@lru_cache(None)
def block(test,l,t):
    T=sum(test[0][l:t]);return T,ceil(F*(cosq(phase(T)/(t-l))+ERR))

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
    for j in range(1,16):
        for i in range(j):
            T,c=block(test,i,j)
            for small in [False,True]:
                if not small and ((first and i==0 and j==15) or j-i<4):continue
                if small:c=ceil(F*(cosq(T/(j-i))+ERR))
                g[i,j,small]=minimum([v-c for v in test[-1][i:j]],box[i:j])
        dp.append(min(dp[i]+g[i,j,k] for i in range(j) for k in [False,True] if (i,j,k) in g))
    def generate(j,r,path):
        if not j:
            if not infeasible(base,box,[(test,path)]):yield test,path
            return
        for i in range(j):
            for k in (False,True):
                if k and path and path[0][2]:continue
                if (i,j,k) in g and dp[i]+g[i,j,k]<=r:
                    yield from generate(i,r-g[i,j,k],((i,j,k),)+path)
    return list(generate(15,0,()))

from scipy.optimize import minimize
B1=3*P/15
def trial(seq):
    assert len(seq)==15 and sorted(seq,reverse=True)==seq and -235<=min(seq) and max(seq)<=418
    def target(x):
        return floor(F*((cosq(P/15)-ERR)*(cosq(x)-ERR)+Q(113366 if x>=0 else 116695,1000000)*(sinq(x)-ERR)))
    return tuple(B1+Q(x,1000) for x in seq),tuple(target(Q(x,1000)) for x in seq)
def tune(x):
    z=x*x
    arcs=[(i,j)for j in range(1,16) for i in range(j)]
    U=np.array([[int(i<=k<j) for k in range(15)]for i,j in arcs])
    V=np.maximum(1e-10,z)
    W=[]
    for i,j in arcs:
        q=V[i:j][list(cycle(j-i))]
        w=np.sqrt(q*np.roll(q,1))
        w.sort()
        W.append(np.pad(w,(0,15-len(w))))
    W=np.array(W)
    C=W[:,0,None]/np.maximum(1.e-12,W)
    C[W==0]=0
    C[:,0]=0
    def objective(x):
        phi=float(B1)+x
        c=.9781476
        s=np.where(x>0,.113366,.116695)
        target=c*np.cos(x)+s*np.sin(x)
        var=(s*np.cos(x)-c*np.sin(x))*z
        T=(U@phi+pi)%(2*pi)-pi
        l=np.zeros(len(T));h=np.ones(len(T))*pi
        for _ in range(32):
            a=(h+l)/2
            y=a+np.arcsin(C*np.sin(a[:,None])).sum(1)
            l=np.where(y<abs(T),a,l)
            h=np.where(y<abs(T),h,a)
        f=np.sqrt(np.maximum(0,1-(C*np.sin(a[:,None]))**2))
        f[:,0]=np.cos(a)
        score=U@(z*target)-(W*f).sum(1)
        slope=U*(var[None,:]+(W[:,0]*np.sin(a)*np.sign(T))[:,None])
        # Treat compressed short runs as additional adversaries.
        mean=U@phi/U.sum(1)
        mass=U@z
        simple=U@(z*target)-mass*np.cos(mean)
        deriv=U*(var[None,:]+(mass*np.sin(mean)/U.sum(1))[:,None])
        return np.r_[score,simple],np.vstack([slope,deriv])
    paths=[]
    y=np.zeros(16)
    for it in range(15):
        cost,grad=objective(y[:-1])
        dp=[(0,[])]
        for j in range(1,16):
            dp.append(min((dp[i][0]+cost[k],dp[i][1]+[k])for i in range(j)
                          for k in (j*(j-1)//2+i,j*(j-1)//2+i+len(arcs))))
        c,p=dp[-1]
        if p in paths:break
        paths.append(p)
        M=np.zeros((len(paths),2*len(arcs)))
        for l,p in enumerate(paths):M[l,p]=1
        def con(y):
            cost,grad=objective(y[:-1]);return M@cost-y[-1]
        def jac(y):
            cost,grad=objective(y[:-1]);return np.c_[M@grad,-np.ones(len(paths))]
        o=minimize(lambda y:-y[-1],y,method='SLSQP',constraints=[dict(type='ineq',fun=con,jac=jac),dict(type='ineq',fun=lambda y:y[:-2]-y[1:-1])],bounds=[(-.235,.418)]*15+[(None,None)],options=dict(ftol=1.e-8,maxiter=45))
        y=o.x
    return c,np.rint(y[:-1]*1000).astype(int).tolist()
def adaptive(lower,caps,z,upper):
  global calls
  base,box=data([max(x,z)for x in lower],caps)
  learned.clear()
  box[-1]=(box[-1][0],F*upper**2//10**6)
  groups=[]
  checked={}
  tried=[]
  calls=0
  # Each bit means a specific direction list, bound and partition.
  ids={}
  clauses={}
  def assign(opt):
    if opt not in ids:
        bit=1<<len(ids)
        ids[opt]=bit
        clauses[bit]=[]
    return ids[opt]
  def save(mask):
    if mask.bit_count()<=12:
        rem=mask
        while rem:
            bit=rem&-rem
            clauses[bit].append(mask)
            rem^=bit
    return mask
  def go(tests,rest,key=0):
    global calls
    calls+=1
    if tests and infeasible(base,box,tests):
        mask=0
        for opt in core:mask|=ids[opt]
        assert mask&key==mask
        return save(mask)
    if not rest:return np.sqrt(np.maximum(X,0))
    point=np.maximum(X,1.e-7) if tests else np.ones(15)
    choices={}
    for k in rest:
        left=[]
        used=0
        for bit,opt in groups[k]:
            for conflict in clauses[bit]:
                if conflict&(key|bit)==conflict:
                    used|=conflict&~bit
                    break
            else:left.append((bit,opt))
        if not left:return save(used)
        choices[k]=left,used
    for it in range(2):
        def price(opt):
            return max(np.dot(v,point) for v in learned[opt])
        opts={k:sorted((price(v),bit,v) for bit,v in choices[k][0]) for k in rest}
        k=max(rest,key=lambda u:(len(opts[u])==1,opts[u][0][0],-len(opts[u])))
        if not tests:k=min(rest,key=lambda u:len(opts[u]));break
        if opts[k][0][0]>1.e3:break
        progress=False
        for u in rest:
            v=opts[u][0][2]
            r=form(*v,point)
            if np.dot(r,point)>1.e3:learned[v].append(r);progress=True
        if not progress:return np.sqrt(np.maximum(X,0))
    used=choices[k][1]
    for _,bit,v in opts[k]:
        result=go(tests+[v],[u for u in rest if k!=u],key|bit)
        if not isinstance(result,int):return result
        assert result&(key|bit)==result
        if result&bit==0:return result
        used|=result&~bit
    assert used&key==used
    return save(used)
  seq=[0]*15
  for turn in range(100):
    if turn<len(seeds):seq=seeds[turn]
    tried.append(seq)
    test=trial(seq)
    opt=options(test,box,base,turn==0,False)
    print(turn,len(opt),seq,flush=True)
    if not opt:print("PASS",z,upper,calls,flush=True);return True
    groups.append([(assign(v),v)for v in opt])
    x=go([],list(range(len(groups))))
    if isinstance(x,int):
        assert x==0
        print("PASS",z,upper,calls,flush=True);return True
    if turn+1<len(seeds):continue
    c,seq=tune(x)
    print(round(c,6),calls,flush=True)
    if c<.00001 or seq in tried:print(x);break
    if calls>120000:break
  print("OPEN",z,upper,calls,flush=True)
  return False

seeds=[[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [57, 57, 57, 57, 57, 57, 57, 57, 57, 24, 24, 24, 24, 24, 1], [101, 101, 101, 101, 100, 98, 98, 94, 94, 22, 22, -60, -102, -195, -235], [215, 215, 215, 215, 215, 215, 215, 215, 215, 41, 30, 0, -39, -221, -221], [176, 176, 176, 176, 176, 176, 176, 176, 176, 5, -9, -65, -81, -235, -235], [330, 330, 330, 330, 330, 330, 330, 330, 330, 234, 234, 234, 234, 234, 234], [290, 290, 290, 290, 290, 290, 290, 290, 290, 102, 92, 74, -121, -121, -121], [268, 268, 268, 268, 268, 268, 268, 268, 268, 20, 20, -89, -89, -235, -235], [201, 201, 201, 201, 201, 201, 201, 201, 201, 26, 26, -74, -105, -211, -235], [282, 282, 282, 282, 282, 282, 282, 282, 282, 54, 48, -82, -104, -181, -181], [317, 317, 317, 317, 317, 317, 317, 317, 317, 63, 26, 15, -97, -97, -235], [308, 308, 308, 308, 308, 308, 308, 308, 308, 59, 24, 7, -170, -184, -235], [324, 324, 324, 324, 324, 324, 324, 324, 324, 87, 66, 44, -47, -75, -192], [317, 317, 317, 317, 317, 317, 317, 317, 317, 86, 67, 37, -37, -111, -235], [311, 311, 311, 311, 311, 311, 311, 311, 311, 84, 69, 19, -23, -169, -228], [301, 301, 301, 301, 301, 301, 301, 301, 301, 47, 15, -12, -95, -235, -235], [305, 305, 305, 305, 305, 305, 305, 305, 305, 70, 48, 1, -44, -217, -235], [300, 300, 300, 300, 300, 300, 300, 300, 300, 56, 36, -21, -51, -225, -235], [295, 295, 295, 295, 295, 295, 295, 295, 295, 36, 5, -15, -187, -187, -235], [291, 291, 291, 291, 291, 291, 291, 291, 291, 32, 4, -22, -144, -235, -235], [292, 292, 292, 292, 292, 292, 292, 292, 292, 41, 20, -32, -104, -235, -235], [288, 288, 288, 288, 288, 288, 288, 288, 288, 34, 9, -39, -132, -235, -235], [296, 296, 296, 296, 296, 296, 296, 296, 296, 55, 30, -17, -100, -204, -235], [243, 243, 243, 243, 243, 243, 243, 243, 243, -12, -12, -83, -131, -131, -235], [229, 229, 229, 229, 229, 229, 229, 229, 229, 23, 23, -88, -88, -216, -235], [254, 254, 254, 254, 254, 254, 254, 254, 254, 38, 38, -79, -79, -235, -235], [223, 223, 223, 223, 223, 223, 223, 223, 223, 15, 8, -68, -97, -235, -235], [248, 248, 248, 248, 248, 248, 248, 248, 248, 46, 46, -73, -73, -235, -235], [265, 265, 265, 265, 265, 265, 265, 265, 265, 12, 7, -71, -94, -235, -235], [262, 262, 262, 262, 262, 262, 262, 262, 262, 13, 13, -79, -86, -235, -235], [279, 279, 279, 279, 279, 279, 279, 279, 279, 24, 6, -58, -112, -235, -235], [274, 274, 274, 274, 274, 274, 274, 274, 274, 56, 51, -66, -66, -235, -235], [270, 270, 270, 270, 270, 270, 270, 270, 270, 49, 48, -71, -73, -235, -235], [138, 138, 138, 138, 138, 138, 138, 138, 127, 20, -8, -36, -146, -212, -235]]
def case(i):
    L=[1000,983,966,949,932,820,820,820,820]+[380,290,130,0,0,0]
    caps=[440,210,190,205,1000,1000]
    bins=[0,220]
    assert 0<=i<len(bins)-1
    print('guard',i,L,caps,bins[i:i+2],flush=True)
    return adaptive(L,caps,bins[i],bins[i+1])
if __name__=='__main__':
    import sys
    assert case(int(sys.argv[1]))
