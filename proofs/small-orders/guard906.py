"""Alternating price check for part of (4,11) at order 14. Run with assertions."""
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
unit=np.eye(14)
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
    # For 0<=T<=14*pi the nearest period lies in the displayed set.
    assert 0<T<48
    return min(abs(T-2*j*P) for j in range(9))
# Positive definiteness of diag(d/F) minus the Hermitian cyclic score.
def indices(n,first,parity):
    a=cycle(n)
    return a if first%2==parity else a[::-1]
def positive(d,T,p,w):
    n=len(d)
    R=ceil(F*(cosq(phase(T))+ERR))
    if n==1:return F*d[0]>R*w[0]
    a=[2*int(d[k]) for k in p]
    b=[int(w[k]) for k in p]
    x,y=0,1
    for k,v in enumerate(a):
        x,y=y,v*y-b[k-1]**2*x
        if k+1<n and y<=0:return False
    s,t=0,1
    for k,v in enumerate(a[1:-1],1):
        s,t=t,v*t-b[k-1]**2*s
    from math import prod
    return F*(y-b[-1]**2*t)-2*R*prod(b)>0
def propose(z,T,p,amp):
    n=len(z)
    p=np.asarray(p)
    w=np.sqrt(z[p]*np.roll(z[p],1))*np.roll(np.array(amp,dtype=float)[p],1)/F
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
        if positive(d,T,p,amp):return d
    return None

def data(L,caps):
    L=[Q(i,1000) for i in L]
    U=[Q(1)]*14
    assert all(l<=u for l,u in zip(L,U))
    rows=[]
    def add(d):
        rows.append([floor(F*d.get(j,0)) for j in range(14)])
    for k in range(13):add({k+1:1,k:-1})
    for k in range(8,13):
        cap=Q(caps[k-8],1000)
        for j in range(7):
            z=max(Q(1,100), (L[k+1]*(6-j)+U[k+1]*j)/6)
            add({k:1,k+1:-1-cap/z,0:-cap*(z+cap)})


    for k,w,c,r in [(10,800,490,1390),(11,760,513,1790),(11,770,476,1490),(11,780,446,1280),(12,770,434,1280),(12,780,409,1130),(13,780,378,1020)]:
        assert c*1000<w*w and r*(1000-c)**2>=1000*(1000000-w*w)
        add({k-1:1,k:-Q(r,1000),0:-Q(w,1000)**2})
    global minima
    minima={11:drop}
    if step:
        minima[12]=1000*step//(1000-drop)
        x=Q(step,1000);lo=L[11];hi=1-Q(drop,1000)
        s=1-2*x/(lo+hi);b=(hi-x)**2-s*hi**2
        add({12:1,11:-s,0:-b})
    l=L[10]
    h=Q(drop,1000)
    s=1-2*h/(1+l)
    b=(1-h)**2-s
    if drop:add({11:1,10:-s,0:-b})
    U[11:]=[1-h]+[1-h-Q(step,1000)]*2
    box=[(floor(F*l*l),ceil(F*u*u)) for l,u in zip(L,U)]
    return rows,box

def minimum(v,box):
    return sum(int(c)*int(b[c<0]) for c,b in zip(v,box))
def accept(rows,box,prices,owners):
    global core
    core=set()
    assert len(rows)==len(prices)==len(owners)
    # A signed residual is minimized directly over the original box.
    z=[0]*14
    for r,p,item in zip(rows,prices,owners):
        u=max(0,int(round(float(p)*10**12)))
        if u:
            if item is not None:core.add(item)
            for j in range(14):z[j]+=u*r[j]
    return minimum(z,box)>0
learned={}
def infeasible(base,box,tests):
    global X;X=np.ones(14)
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
        M=np.empty((len(rows),15))
        M[:,:14]=np.asarray(rows)/F
        M[:,-1]=1.
        M[:len(base),-1]=0.
        sol=linprog(np.r_[np.zeros(14),-1.],A_ub=M,b_ub=np.zeros(len(rows)),bounds=bounds,
                    method="highs-ds",options={"threads":1,"dual_feasibility_tolerance":1.e-9,
                                              "primal_feasibility_tolerance":1.e-9})
        if not sol.success:return False
        if accept(rows,box,-sol.ineqlin.marginals,owners):return True
        point=sol.x[:14];X=point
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
        assert not small
        T,c=block(test,l,t)
        p=indices(t-l,l,test[1])
        amp=test[2][l:t]
        d=None if z is None else propose(z[l:t],T,p,amp)
        if d is None:
            if min(amp)==max(amp):d=[-((-c*amp[0])//F)]*len(amp)
            else:
                d=[0]*len(amp)
                for k,s in enumerate(p):
                    d[s]=(amp[s]+amp[p[k-1]]+1)//2
        for k in range(l,t):v[k]-=d[k-l]
    return v
def options(test,box,base,first,excluded):
    dp=[0];g={}
    start=np.array([max(1.e-6,(l+h)/(2*F))for l,h in box])
    for j in range(1,15):
        for i in range(j):
            path=((i,j,False),)
            g[i,j,False]=max(minimum(form(test,path,p)[i:j],box[i:j])for p in (None,start))
        dp.append(min(dp[i]+g[i,j,False] for i in range(j)))
    def generate(j,r,path):
        if not j:
            if first and all((7*(t-l))%24>=(t-l) and (7*(t-l))%24<=24-(t-l)for l,t,_ in path):return
            if not infeasible(base,box,[(test,path)]):yield test,path
            return
        for i in range(j):
            for k in (False,True):
                if k and path and path[0][2]:continue
                if (i,j,k) in g and dp[i]+g[i,j,k]<=r:
                    yield from generate(i,r-g[i,j,k],((i,j,k),)+path)
    return list(generate(14,0,()))

from scipy.optimize import minimize
def setup():
    global B1,cap,C0,S0
    a,b,d,e,cap,C0,S0=(5,7,11,12,202,982750,16008)
    B1=(Q(a,d)+Q(b,e))*P/2
    D=B1-a*P/d
    assert D>Q(cap,1000)
    for t,h in [(-D,d),(D,e)]:
        assert cosq(P/h)-ERR>Q(C0,10**6)*(cosq(t)+ERR)+Q(S0,10**6)*sinq(t)+ERR
    block.cache_clear()

def trial(seq):
    if len(seq)==14:seq=seq+[0]+[1000]*14
    seq,par,amp=seq[:14],seq[14],seq[15:]
    assert par in (0,1) and len(amp)==14 and all(isinstance(v,int)and 0<v<=3000 for v in amp)
    for i in range(1,14):
        if i%2==par:assert amp[i]<=amp[i-1]
        else:
            assert amp[i]>=amp[i-1] and amp[i]*(1000-minima.get(i,0))<=1000*amp[i-1]
    assert len(seq)==14 and -cap<=min(seq) and max(seq)<=cap
    def target(x):
        return floor(F*(Q(C0,10**6)*(cosq(x)-ERR)+Q(S0,10**6)*sinq(x)-ERR))
    return tuple(B1+Q(x,1000) for x in seq),par,tuple(a*(F//1000)for a in amp),tuple(target(Q(x,1000))*a//1000 for x,a in zip(seq,amp))
def tune(x):
    return max(tt(x,k)for k in (0,1))
def tt(x,k):
    z=x*x
    arcs=[(i,j)for j in range(1,15) for i in range(j)]
    U=np.array([[int(i<=k<j) for k in range(14)]for i,j in arcs])
    V=np.maximum(1e-10,z)
    W=[]
    for i,j in arcs:
        p=np.array(indices(j-i,i,k))+i
        w=np.zeros(14)
        w[p]=np.sqrt(V[p]*np.roll(V[p],-1))
        W.append(w)
    W=np.array(W)
    inds=[i for i in range(1,14)if i%2==k or i in minima]
    M0=np.array([[(int(j>=i)*(1 if i%2==k else -1))for j in range(14)]for i in inds])
    def objective(y):
        x=y[:14]
        amp=1-y[14:]@M0
        phi=float(B1)+x
        c=C0/10**6
        s=S0/10**6
        target=c*np.cos(x)+s*np.sin(x)
        var=(s*np.cos(x)-c*np.sin(x))*z
        T=(U@phi+pi)%(2*pi)-pi
        w=W*amp
        w[w<=0]=np.inf
        idx=(np.arange(len(w)),np.argmin(w,axis=1))
        C=w[idx][:,None]/w
        C[idx]=0
        l=np.zeros(len(T));h=np.ones(len(T))*pi
        for _ in range(27):
            a=(h+l)/2
            y=a+np.arcsin(C*np.sin(a[:,None])).sum(1)
            l=np.where(y<abs(T),a,l)
            h=np.where(y<abs(T),h,a)
        f=np.sqrt(np.maximum(0,1-(C*np.sin(a[:,None]))**2))
        f[idx]=np.cos(a)
        prices=U*(z*target)-W*f
        score=prices@amp
        slope=U*((amp*var)[None,:]+(w[idx]*np.sin(a)*np.sign(T))[:,None])
        return score,np.c_[slope,-prices@M0.T]
    paths=[]
    y=np.zeros(15+len(inds))
    def limits(u):
        a=1-u[14:-1]@M0
        return np.r_[a-.025,[a[i-1]-(1-g/1000)*a[i] for i,g in minima.items() if i%2!=k]]
    for it in range(14):
        cost,grad=objective(y[:-1])
        dp=[(0,[])]
        for j in range(1,15):
            dp.append(min((dp[i][0]+cost[k],dp[i][1]+[k])for i in range(j)
                          for k in (j*(j-1)//2+i,)))
        c,p=dp[-1]
        if p in paths:break
        paths.append(p)
        M=np.zeros((len(paths),len(arcs)))
        for l,p in enumerate(paths):M[l,p]=1
        def con(y):
            cost,grad=objective(y[:-1]);return M@cost-y[-1]
        def jac(y):
            cost,grad=objective(y[:-1]);return np.c_[M@grad,-np.ones(len(paths))]
        o=minimize(lambda y:-y[-1],y,method='SLSQP',constraints=[dict(type='ineq',fun=con,jac=jac),dict(type="ineq",fun=limits)],bounds=[(-cap/1000,cap/1000)]*14+[(0,.975)]*len(inds)+[(None,None)],options=dict(ftol=1.e-8,maxiter=45))
        y=o.x
    amp=[1000]
    for i,w in enumerate((1-y[14:-1]@M0)[1:],1):
        a=max(1,int(round(1000*w)))
        if i%2==k:amp.append(min(a,amp[-1]))
        else:amp.append(max(amp[-1],min(a,amp[-1]*1000//(1000-minima.get(i,0)))))
    return c,np.rint(y[:14]*1000).astype(int).tolist()+[k]+amp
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
    point=np.maximum(X,1.e-7) if tests else np.ones(14)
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
  seq=[0]*14
  for turn in range(120):
    tried.append(seq)
    test=trial(seq) if turn else ((7*P/12,)*14,0,(F,)*14,(floor(F*(cosq(P/12)-ERR)),)*14)
    opt=options(test,box,base,turn==0,False)
    print(turn,len(opt),seq,flush=True)
    if not opt:print("PASS",z,upper,calls,flush=True);return True
    groups.append([(assign(v),v)for v in opt])
    x=go([],list(range(len(groups))))
    if isinstance(x,int):
        assert x==0
        print("PASS",z,upper,calls,flush=True);return True
    c,seq=tune(x)
    print(round(c,6),calls,flush=True)
    if turn==0:seq=[0]*14;continue
    if c<.00001 or seq in tried:print(x);break
    if calls>120000:break
  print("OPEN",z,upper,calls,flush=True)
  return False




if __name__=="__main__":
    import sys
    index=int(sys.argv[1])
    b,index=divmod(index,4)
    edge=[0,170,345]
    assert 0<=b<=1
    setup()
    drop,l,ceiling=[(220,417,360),(350,297,480)][index%2]
    step=185 if index>=2 else 0
    L=[1000-i*18 for i in range(4)]+[925,910,895,880]+[777]*3+[l,0,0]
    assert adaptive(L,[1000,1000,ceiling,1000 if step else 185,1000],edge[b],min(1000-drop-step,edge[b+1]))
