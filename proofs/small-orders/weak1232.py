"""Common squared-radius prices in orders 8 through 14. Requires assertions."""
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

def floor(x):
    return int(x//1)
def ceil(x):
    return -floor(-x)
@lru_cache(None)
def cosq(x):
    assert abs(x)<4
    return Q(floor(10**14*sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(16))),10**14)
def sinq(x):
    assert abs(x)<1.4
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
    assert len(L)==n and L[0]==1000 and all(0<=a<=1000 for a in L)
    L=[Q(i,1000) for i in L]
    U=[Q(1)]*n
    rows=[]
    def add(d):
        rows.append([floor(F*d.get(j,0)) for j in range(n)])
    for k in range(n-1):add({k+1:1,k:-1})
    for k,c in caps.items():
        assert 1<k<n
        cap=Q(c,1000)
        for j in range(7):
            z=max(Q(1,100), (L[k]*(6-j)+U[k]*j)/6)
            add({k-1:1,k:-1-cap/z,0:-cap*(z+cap)})
    for k,w,c,r in prices:
        assert 1<k<n and c*1000<w*w and r*(1000-c)**2>=1000*(1000000-w*w)
        add({k-1:1,k:-Q(r,1000),0:-Q(w,1000)**2})
    for k,h in drops.items():
        assert 1<k<n
        lo,hi=L[k-1],U[k-1]
        h=Q(h,1000)
        assert lo>=h and lo<=hi
        s=1-2*h/(hi+lo);intercept=(hi-h)**2-s*hi**2
        add({k:1,k-1:-s,0:-intercept})
        for i in range(k,n):U[i]=min(U[i],hi-h)
    for k,h in limits.items():U[k-1]=min(U[k-1],Q(h,1000))
    assert all(l<=u for l,u in zip(L,U))
    box=[(floor(F*l*l),ceil(F*u*u)) for l,u in zip(L,U)]
    global limits0
    limits0=list(zip(L,U))

    return rows,box

def minimum(v,box):
    return sum(int(c)*int(b[c<0]) for c,b in zip(v,box))
def accept(rows,box,prices,owners):
    global core
    core=set()
    assert len(rows)==len(prices)==len(owners)
    # A signed residual is minimized directly over the original box.
    z=[0]*n
    for r,p,item in zip(rows,prices,owners):
        u=max(0,int(round(float(p)*10**12)))
        if u:
            if item is not None:core.add(item)
            for j in range(n):z[j]+=u*r[j]
    return minimum(z,box)>0
learned={}
def infeasible(base,box,tests):
    global X;X=np.ones(n)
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
        M=np.empty((len(rows),n+1))
        M[:,:n]=np.asarray(rows)/F
        M[:,-1]=1.
        M[:len(base),-1]=0.
        sol=linprog(np.r_[np.zeros(n),-1.],A_ub=M,b_ub=np.zeros(len(rows)),bounds=bounds,
                    method="highs-ds",options={"threads":1,"dual_feasibility_tolerance":1.e-9,
                                              "primal_feasibility_tolerance":1.e-9})
        if not sol.success:return False
        if accept(rows,box,-sol.ineqlin.marginals,owners):return True
        point=sol.x[:n];X=point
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
    if not path:return list(test)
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
    if len(test)>4 and path[-1][1]==n:
        row=test[3][path[-1][0]]
        for k in range(n):v[k]+=row[k]
    return v
def options(test,box,base,first,excluded):
    dp=[0];g={}
    start=np.array([max(1.e-6,(l+h)/(2*F))for l,h in box])
    for j in range(1,n+1):
        for i in range(j):
            path=((i,j,False),)
            g[i,j,False]=max(minimum(form(test,path,p)[i:j],box[i:j])for p in (None,start))
            if len(test)>4 and j==n:g[i,j,False]+=minimum(test[3][i][:i],box[:i])
        dp.append(min(dp[i]+g[i,j,False] for i in range(j)))
    def generate(j,r,path):
        if not j:
            if not infeasible(base,box,[(test,path)]):yield test,path
            return
        for i in range(j):
            for k in (False,True):
                if k and path and path[0][2]:continue
                if (i,j,k) in g and dp[i]+g[i,j,k]<=r:
                    yield from generate(i,r-g[i,j,k],((i,j,k),)+path)
    return list(generate(n,0,()))


def setup(order,sides,price_rows=(),gap_floors=None,upper=None,negative=-900):
    global B1,cap,C0,S0,H,J,U0,V0,SIDE,n,prices,drops,limits,bot
    n=order
    assert 8<=n<=14
    prices=price_rows
    limits=upper or {}
    drops=gap_floors or {}
    U0,V0,H,J,SIDE=sides
    a,b,d,e=U0,V0,H,J
    assert 0<a<=d<=n and 0<b<=e<=n and a*e<b*d
    assert a%2==b%2==1 and 0<SIDE<1000
    bot=negative
    B1=(Q(a,d)+Q(b,e))*P/2
    D=B1-a*P/d
    cap=floor(D*1000)
    assert Q(0)<Q(cap,1000)<D<Q(1,2) and B1+Q(bot,1000)>0 and -1000<=bot<0
    from math import cos
    C0=int(5e5*(cos(pi/d)+cos(pi/e))/cos(float(D)))-3
    S0=round(5e5*(cos(pi/e)-cos(pi/d))/sin(float(D)))
    print("directions",sides,C0,S0,cap,bot,flush=True)
    for t,h in [(-D,d),(D,e)]:
        assert cosq(P/h)-ERR>Q(C0,10**6)*(cosq(t)+ERR)+Q(S0,10**6)*sinq(t)+ERR
    block.cache_clear()

def trial(seq):
    if len(seq)==n:seq=seq+[0]+[1000]*n+[0,0]+[1]*n
    rest=seq[2*n+1:]
    seq=seq[:2*n+1]
    assert len(rest)==n+2 and min(rest)>=0
    cuts=[Q(max(w,2),1000)for w in rest[2:]]
    kappa=Q(kup,1000)
    x,y=cuts[-2:]
    w,u=[Q(v,10**6)/a for v,a in zip(rest[:2],(x,y))]

    # w times x times upper swap inequality, u times y times lower
    # input inequality. All costs in the final indecomposable block.
    c=cosq(P/J)-ERR
    f=cosq(V0*P/J)+ERR
    toll=[]
    for i in range(n):
        v=[Q(0)]*n
        def subtract(a,b,m):
            v[a]-=m*cuts[b]/(2*cuts[a])
            v[b]-=m*cuts[a]/(2*cuts[b])
        if i==n-1:
            subtract(n-2,n-1,kappa*w)
            v[n-1]+=u*(c-f)
        else:
            subtract(n-2,n-1,w)
            v[n-1]+=u*c
            subtract(n-1,i,u)
            if i==n-2:v[n-2]+=w
            else:subtract(n-2,i,w)
        toll.append(tuple(floor(F*z)for z in v))

    seq,par,amp=seq[:n],seq[n],seq[n+1:]
    assert par in (0,1) and len(amp)==n and all(isinstance(v,int)and 0<v<=50000 for v in amp)
    for i in range(1,n):
        if i%2==par:assert amp[i]<=amp[i-1]
        else:
            assert amp[i]>=amp[i-1]
    assert len(seq)==n and bot*1000<=min(seq) and max(seq)<=800000
    def target(x):
        return floor(F*(Q(C0,10**6)*(cosq(x)-ERR)+Q(S0,10**6)*sinq(x)-ERR))
    def side(x):
        u=x+B1-U0*P/H
        assert -1<u<Q(14,10)
        return floor(F*((cosq(P/H)-ERR)*(cosq(u)-ERR)+Q(SIDE,1000)*(sinq(u)-ERR)))
    def right(x):
        u=V0*P/J-B1-x
        assert -1<u<Q(14,10)
        return floor(F*((cosq(P/J)-ERR)*(cosq(u)-ERR)+Q(ceil(3142/J),1000)*(sinq(u)-ERR)))
    penalty=ceil(F*error*max(Q(max(amp),1000),Q(amp[-1],1000)+w+u))
    return [(tuple(B1+Q(x,1000000) for x in seq),par,tuple(a*(F//1000)for a in amp),tuple(toll),tuple(f(Q(x,1000000))*a//1000-(penalty if i==0 else 0) for i,(x,a) in enumerate(zip(seq,amp)))) for f in (target,side,right)]
proposals=[
[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
[97468, 97468, 97468, 97468, 97468, 97468, 97468, 97468, 97468, 97468, 198115, 579861, 1, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 794, 0, 0, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 710, 490],
[-75532, -75532, -75532, -75532, -75532, -75532, -75532, -75532, -75532, -75532, -141798, 473431, 1, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 0, 0, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 767, 292],
[74192, 74192, 74192, 74192, 74192, 74192, 74192, 74192, 74192, 77597, 85883, 800000, 1, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 0, 210333, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 819, 767, 292],
[23329, 23329, 23329, 23329, 23329, 23329, 17155, 17056, 17056, 21136, 21437, 715950, 1, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 0, 102824, 1000, 1000, 1000, 1000, 1000, 1000, 925, 893, 893, 796, 754, 292],
[143490, 143490, 143490, 143490, 143490, 143490, 143490, 143490, 143490, 143758, 143758, 620598, 1, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 0, 117588, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 710, 710, 343],
[45011, 45011, 45011, 45011, 45011, 45011, 45011, 55191, 57259, 66701, 66701, 701912, 1, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 0, 52728, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 850, 827, 710, 710, 318],
[120522, 120522, 120522, 120522, 120522, 143723, 126688, 131069, 134345, 162159, 162159, 679243, 1, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 0, 45754, 1000, 1000, 1000, 1000, 1000, 890, 870, 850, 836, 710, 710, 386],
[61418, 61418, 61418, 61418, 61418, 63036, 63036, 67575, 67575, 80824, 80824, 800000, 1, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 0, 142134, 1000, 1000, 1000, 1000, 1000, 982, 982, 935, 935, 733, 733, 292],
[79065, 79065, 79065, 79244, 79244, 87062, 87805, 102369, 107111, 138841, 138841, 730346, 1, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 0, 60912, 1000, 1000, 1000, 999, 999, 940, 935, 850, 827, 710, 710, 351],
[25827, 25827, 25827, 25827, 26430, 26430, 21278, 21898, 21898, 24146, 24641, 692816, 1, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 0, 65779, 1000, 1000, 1000, 1000, 961, 961, 950, 855, 855, 740, 710, 292],
[45639, 45639, 45639, 45213, 45644, 46438, 44236, 47476, 49114, 58852, 58852, 726070, 1, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 0, 81371, 1000, 1000, 1000, 993, 985, 971, 902, 850, 827, 710, 710, 297]
]
def adaptive(lower,caps,z,upper):
  global calls
  base,box=data([max(x,z)for x in lower],caps)
  learned.clear()
  box[-1]=(box[-1][0],min(box[-1][1],F*upper**2//10**6))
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
    if calls>51000:return np.sqrt(np.maximum(X,0))
    if tests and infeasible(base,box,tests):
        mask=0
        for opt in core:mask|=ids[opt]
        assert mask&key==mask
        return save(mask)
    if not rest:return np.sqrt(np.maximum(X,0))
    point=np.maximum(X,1.e-7) if tests else np.ones(n)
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
  seq=[0]*n
  for turn,seq in enumerate(proposals):
    if turn<2:assert seq==[0]*12
    tried.append(seq)
    test=trial(seq) if turn else [((U0*P/H,)*n,0,(F,)*n,(floor(F*(cosq(P/H)-ERR)),)*n)]
    if turn==1:test=[((V0*P/J,)*n,0,(F,)*n,(floor(F*(cosq(P/J)-ERR)),)*n)]
    if turn<2:
        ang,par,a,v=test[0]
        test=[(ang,par,a,(v[0]-ceil(F*error),)+v[1:])]
    opt=options(test[0],box,base,turn+1 if turn<2 else 0,False)
    if min(seq[:n])<-cap*1000:
        sign=[floor(F*((sinq(u-U0*P/H)-ERR)*w/F))for u,w in zip(test[0][0],test[0][2])]
        if minimum(sign,box)<0:opt+=options(test[1],box,base,False,False)
    if max(seq[:n])>cap*1000:
        sign=[floor(F*((sinq(V0*P/J-u)-ERR)*w/F))for u,w in zip(test[0][0],test[0][2])]
        if minimum(sign,box)<0:opt+=options(test[2],box,base,False,False)
    weights=test[0][2]
    for i in range(1,n):
        if weights[i]>weights[i-1]:
            row=[0]*n
            row[i-1]=floor(F*Q(weights[i-1],weights[i])**2)
            row[i]=-F
            learned[(tuple(row),())]=[row]
            opt.append((tuple(row),()))
    print(turn,len(opt),seq,flush=True)
    if not opt:print("PASS",z,upper,calls,flush=True);return True
    groups.append([(assign(v),v)for v in opt])
    x=go([],list(range(len(groups))))
    if isinstance(x,int):
        assert x==0
        print("PASS",z,upper,calls,flush=True);return True
  print("OPEN",z,upper,calls,flush=True)
  return False






if __name__=='__main__':
    # Aggregate l1 error 0.0182. No spectral tie filter on perturbed laws.
    error=Q(182,10000)
    kup=2000
    setup(12,(7,9,11,12,286),negative=-750)
    assert adaptive([1000,710,710,710,710,710,710,710,710,710,710,292],{},0,490)
