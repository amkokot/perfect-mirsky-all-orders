"""Rank-dependent direction proof for the order-15 (7,9) chamber. Exploratory until all required domains pass."""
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
B=P/8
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
    # For 0<=T<=50 the nearest period lies in the displayed set.
    assert 0<T<51
    return min(abs(T-2*j*P) for j in range(9))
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
    U=[Q(1)]*15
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
    add({13:1,14:-2,0:-Q(9,16)})
    add({0:Q(345,1000),8:-1,9:1})
    # Upper chord for (sqrt(X_9)-11/45)^2 on [.83^2,1].
    h=Q(11,45)
    l=Q(83,100)
    s=1-2*h/(1+l)
    b=(1-h)**2-s
    add({9:1,8:-s,0:-b})
    U[9:]=[Q(756,1000)]*6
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
    T=(t-l)*P-sum(test[0][l:t]);return T,ceil(F*(cosq(phase(T)/(t-l))+ERR))

def form(test,path,z=None):
    v=list(test[-1])
    for l,t,small in path:
        T,c=block(test,l,t)
        if small and t-l>1:c=ceil(F*(cosq(P-T/(t-l))+ERR))
        d=None if small or z is None else propose(z[l:t],T)
        for k in range(l,t):v[k]-=c if d is None else d[k-l]
    return v
def options(test,box,base,first,excluded):
    dp=[0];g={}
    for j in range(1,16):
        for i in range(j):
            T,c=block(test,i,j)
            for small in [False]:

                if small and j-i>1:c=ceil(F*(cosq(P-T/(j-i))+ERR))
                g[i,j,small]=minimum([v-c for v in test[-1][i:j]],box[i:j])
        dp.append(min(dp[i]+g[i,j,k] for i in range(j) for k in [False,True] if (i,j,k) in g))
    def generate(j,r,path):
        if not j:
            if first and all((13*(t-l))%28>=(t-l) and (13*(t-l))%28<=28-(t-l) for l,t,_ in path):return
            if not infeasible(base,box,[(test,path)]):yield test,path
            return
        for i in range(j):
            for k in (False,True):
                if k and path and path[0][2]:continue
                if (i,j,k) in g and dp[i]+g[i,j,k]<=r:
                    yield from generate(i,r-g[i,j,k],((i,j,k),)+path)
    return list(generate(15,0,()))

from scipy.optimize import minimize
B1=P/8
def trial(seq):
    assert len(seq)==15 and -560<=min(seq) and max(seq)<=305
    phi=tuple(B1+Q(x,1000) for x in seq)
    def target(x):
        return floor(F*(Q(987637,10**6)*(cosq(x)-ERR)-Q(7430,10**6)*(sinq(x)+ERR)))
    def side(x):
        u=x+B-P/14
        assert -1<u<1
        return floor(F*((cosq(P/14)-ERR)*(cosq(u)-ERR)+Q(18,100)*(sinq(u)-ERR)))
    return [(phi,tuple(f(Q(x,1000)) for x in seq)) for f in (target,side)]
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
        c=.987637
        s=-.007430
        target=c*np.cos(x)+s*np.sin(x)
        var=(s*np.cos(x)-c*np.sin(x))*z
        dx=phi-pi/14
        side=np.cos(pi/14)*np.cos(dx)+.18*np.sin(dx)
        vart=(.18*np.cos(dx)-np.cos(pi/14)*np.sin(dx))*z
        T=(U@(phi-pi)+pi)%(2*pi)-pi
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
        extra=z@(side-target)
        add=vart-var
        # The second global target applies to the whole path.
        return score,slope,extra,add
    paths=[]
    y=np.zeros(16)
    for it in range(15):
        cost,grad,extra,add=objective(y[:-1])
        dp=[(0,[])]
        for j in range(1,16):
            dp.append(min((dp[i][0]+cost[k],dp[i][1]+[k])for i in range(j)
                          for k in (j*(j-1)//2+i,)))
        c,p=dp[-1]
        c+=min(0,extra)
        if p in paths:break
        paths.append(p)
        M=np.zeros((len(paths),len(arcs)))
        for l,p in enumerate(paths):M[l,p]=1
        def con(y):
            cost,grad,extra,add=objective(y[:-1]);return np.r_[M@cost-y[-1],M@cost+extra-y[-1]]
        def jac(y):
            cost,grad,extra,add=objective(y[:-1]);return np.c_[np.vstack([M@grad,M@grad+add]),-np.ones(2*len(paths))]
        o=minimize(lambda y:-y[-1],y,method='SLSQP',constraints=[dict(type='ineq',fun=con,jac=jac)],bounds=[(-.560,.305)]*15+[(None,None)],options=dict(ftol=1.e-8,maxiter=45))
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
  for turn in range(120):
    if turn<len(seeds):seq=seeds[turn]
    tried.append(seq)
    test=trial(seq) if turn else [((P/14,)*15,(floor(F*(cosq(P/14)-ERR)),)*15)]
    opt=options(test[0],box,base,turn==0,False)
    if min(seq)<-168:opt+=options(test[1],box,base,False,False)
    print(turn,len(opt),seq,flush=True)
    if not opt:print("PASS",z,upper,calls,flush=True);return True
    groups.append([(assign(v),v)for v in opt])
    if turn+1<len(seeds):continue
    x=go([],list(range(len(groups))))
    if isinstance(x,int):
        assert x==0
        print("PASS",z,upper,calls,flush=True);return True
    if turn+1<len(seeds):continue
    c,seq=tune(x)
    print(round(c,6),calls,flush=True)
    if turn==0:seq=[0]*15;continue
    if c<.00001 or seq in tried:print(x);break
    if calls>120000:break
  print("OPEN",z,upper,calls,flush=True)
  return False



for x,b in [(P/14-B,P/14),(2*P/9-B,P/9)]:
    assert cosq(b)-ERR>Q(987637,10**6)*(cosq(x)+ERR)-Q(7430,10**6)*(sinq(x)-ERR)
assert P/14<B-Q(168,1000) and B+Q(305,1000)<2*P/9
assert P/14-2*P*460/(1024*63)+ERR<Q(18,100)
L=[1000,986,972,958,944,930,916,830,830,430,310,170,0,0,0]
caps=[420,170,220,190,1000,1000]

seeds=[[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [165, 165, 165, 165, 165, 165, 165, 165, 232, 175, 305, 207, 207, 0, 0], [121, 121, 121, 121, 121, 131, 146, 172, 172, 149, 149, 42, 36, 36, 132], [98, 98, 98, 105, 105, 115, 119, 146, 146, -53, -53, -168, -168, -168, 21], [91, 91, 91, 96, 96, 107, 107, 136, 136, 39, 53, -74, -9, -168, -58], [91, 91, 91, 96, 96, 107, 110, 128, 136, 158, 158, 111, 158, -26, 13], [148, 152, 152, 152, 152, 179, 185, 206, 217, 42, 88, -79, -128, -128, 161], [120, 120, 120, 120, 120, 139, 139, 179, 179, -168, -168, -168, -168, -168, -168], [139, 139, 139, 139, 139, 168, 168, 209, 209, -109, -65, -162, -168, -168, -50], [154, 154, 160, 169, 174, 180, 186, 186, 218, -168, -168, -168, -168, -168, 0], [127, 127, 135, 138, 138, 149, 153, 175, 175, -18, -20, -66, -35, -168, -47], [142, 143, 145, 151, 154, 165, 171, 196, 198, 9, 77, 10, 16, -98, 112], [145, 145, 145, 151, 153, 170, 175, 191, 205, -168, -168, -168, -168, -168, 0], [141, 141, 147, 147, 155, 164, 170, 189, 199, -168, -168, -168, -168, -168, -1], [145, 145, 145, 154, 155, 169, 174, 192, 204, -21, -23, -166, -168, -168, -17], [117, 117, 117, 123, 127, 136, 141, 160, 160, 7, 7, -159, -155, -168, 34], [129, 129, 129, 137, 141, 151, 156, 184, 184, 67, 67, -23, -23, -168, -67], [136, 136, 139, 139, 154, 159, 164, 179, 187, -74, -80, -168, -168, -168, 8], [132, 132, 132, 138, 143, 154, 154, 174, 183, -83, -83, -168, -168, -168, 7], [126, 126, 126, 133, 133, 148, 148, 170, 176, -69, -77, -168, -168, -168, 1], [106, 106, 110, 110, 110, 124, 128, 154, 157, -5, -5, -121, -133, -168, -34], [139, 140, 140, 144, 151, 162, 168, 190, 196, -32, -34, -141, -141, -168, 27], [130, 130, 130, 138, 143, 152, 157, 179, 187, -168, -168, -168, -168, -168, 0], [129, 129, 129, 135, 140, 150, 155, 177, 182, -168, -168, -168, -168, -168, -1], [112, 112, 112, 114, 118, 131, 135, 167, 167, -168, -168, -168, -168, -168, -168], [106, 106, 107, 112, 112, 124, 128, 154, 157, -168, -168, -168, -168, -168, -168], [116, 116, 119, 119, 119, 135, 140, 161, 161, -119, -126, -168, -168, -168, -34], [119, 120, 120, 126, 127, 139, 143, 167, 168, -79, -89, -168, -168, -168, 6], [138, 141, 146, 147, 155, 159, 166, 183, 194, -168, -168, -168, -168, -168, -1], [137, 139, 139, 146, 148, 160, 166, 185, 194, -168, -168, -168, -168, -168, 0], [126, 126, 128, 134, 137, 147, 152, 175, 181, -168, -168, -168, -168, -168, -168], [14, 14, 14, 15, 16, 18, 19, 16, 16, 176, 176, -114, 56, 56, 160], [62, 62, 66, 66, 67, 72, 75, 91, 93, 68, 68, -93, 20, -153, 2]]
def case(i):
    bins=[0,120]
    assert 0<=i<len(bins)-1
    print(i,L,caps,bins[i:i+2],flush=True)
    return adaptive(L,caps,bins[i],bins[i+1])
if __name__=="__main__":
    import sys
    assert case(int(sys.argv[1]))
