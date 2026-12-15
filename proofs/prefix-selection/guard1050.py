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
    v=list(test[-1])
    for l,t,small in path:
        if t==n and len(test)>=3:
            for k in range(n):v[k]+=test[1][l][k]
        T,c=block(test,l,t)
        if small and t-l>1:c=ceil(F*(cosq(P-T/(t-l))+ERR))
        d=None if small or z is None else propose(z[l:t],T)
        for k in range(l,t):v[k]-=c if d is None else d[k-l]
    return v
def options(test,box,base,first,excluded):
    constraints=[]
    if excluded:
        test=(test[0],test[1],excluded,test[-1])
        if excluded==1:sign=[floor(F*(sinq(u-U0*P/H)-ERR))for u in test[0]]
        else:sign=[floor(F*(sinq(V0*P/J-u)-ERR))for u in test[0]]
        constraints.append(sign)
    dp=[0];g={}
    for j in range(1,n+1):
        for i in range(j):
            T,c=block(test,i,j)
            for small in [False]:

                if small and j-i>1:c=ceil(F*(cosq(P-T/(j-i))+ERR))
                g[i,j,small]=minimum([v-c for v in test[-1][i:j]],box[i:j])
                if j==n and len(test)>=3:g[i,j,small]+=minimum(test[1][i],box)
        dp.append(min(dp[i]+g[i,j,k] for i in range(j) for k in [False,True] if (i,j,k) in g))
    def generate(j,r,path):
        if not j:
            if first==1 and all(k<=U0*k%(2*H)<=2*H-k for k in (t-l for l,t,_ in path)):return
            if first==2 and all(k<=V0*k%(2*J)<=2*J-k for k in (t-l for l,t,_ in path)):return
            item=(test,path)
            if item not in learned:learned[item]=[form(*item)]+constraints
            if not infeasible(base,box,[item]):yield item
            return
        for i in range(j):
            for k in (False,True):
                if k and path and path[0][2]:continue
                if (i,j,k) in g and dp[i]+g[i,j,k]<=r:
                    yield from generate(i,r-g[i,j,k],((i,j,k),)+path)
    return list(generate(n,0,()))

from scipy.optimize import minimize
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
    if len(seq)==n:seq=seq+[0,0]+[1]*n
    assert len(seq)==2*n+2 and min(seq[n:n+2])>=0
    cuts=[Q(max(w,2),1000)for w in seq[n+2:]]
    kappa=Q(kup,1000)
    x,y=cuts[-2:]
    w,u=[Q(v,10**6)/a for v,a in zip(seq[n:n+2],(x,y))]
    seq=seq[:n]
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
    return [(tuple(B1+Q(x,1000000) for x in seq),tuple(toll),tuple(f(Q(x,1000000)) for x in seq)) for f in (target,side,right)]
def tune(x):
    z=x*x
    arcs=[(i,j)for j in range(1,n+1) for i in range(j)]
    c=np.cos(pi/J)
    k=kup/1000
    bonus=np.array([([x[-2]-x[-1],c*x[-1]-x[-2]] if i==n-2 else [-k*x[-1],(c-np.cos(V0*pi/J))*x[-1]] if i==n-1 else [-x[-1]-x[i],c*x[-1]-x[i]]) if j==n else [0,0] for i,j in arcs])
    U=np.array([[int(i<=k<j) for k in range(n)]for i,j in arcs])
    V=np.maximum(1e-10,z)
    W=[]
    for i,j in arcs:
        q=V[i:j][list(cycle(j-i))]
        w=np.sqrt(q*np.roll(q,1))
        w.sort()
        W.append(np.pad(w,(0,n-len(w))))
    W=np.array(W)
    C=W[:,0,None]/np.maximum(1.e-12,W)
    C[W==0]=0
    C[:,0]=0
    def objective(y):
        omega=y[-2:];x=y[:-2]
        phi=float(B1)+x
        c=C0/10**6
        s=S0/10**6
        target=c*np.cos(x)+s*np.sin(x)
        var=(s*np.cos(x)-c*np.sin(x))*z
        dx=phi-U0*pi/H
        side=np.cos(pi/H)*np.cos(dx)+(SIDE/1000)*np.sin(dx)
        vart=((SIDE/1000)*np.cos(dx)-np.cos(pi/H)*np.sin(dx))*z
        dr=V0*pi/J-phi
        rside=ceil(3142/J)/1000
        right=np.cos(pi/J)*np.cos(dr)+rside*np.sin(dr)
        vr=(np.cos(pi/J)*np.sin(dr)-rside*np.cos(dr))*z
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
        return score+bonus@omega,np.c_[slope,bonus],np.array([z@(side-target),z@(right-target)]),np.c_[np.array([vart-var,vr-var]),np.zeros((2,2))]
    paths=[]
    y=np.zeros(n+3)
    for it in range(35):
        cost,grad,extra,add=objective(y[:-1])
        dp=[(0,[])]
        for j in range(1,n+1):
            dp.append(min((dp[i][0]+cost[k],dp[i][1]+[k])for i in range(j)
                          for k in (j*(j-1)//2+i,)))
        c,p=dp[-1]
        c+=min(0,min(extra))
        if p in paths:break
        paths.append(p)
        M=np.zeros((len(paths),len(arcs)))
        for l,p in enumerate(paths):M[l,p]=1
        def con(y):
            cost,grad,extra,add=objective(y[:-1]);return np.r_[M@cost-y[-1],M@cost+extra[0]-y[-1],M@cost+extra[1]-y[-1]]
        def jac(y):
            cost,grad,extra,add=objective(y[:-1]);return np.c_[np.vstack([M@grad,M@grad+add[0],M@grad+add[1]]),-np.ones(3*len(paths))]
        o=minimize(lambda y:-y[-1],y,method='SLSQP',constraints=[dict(type='ineq',fun=con,jac=jac)],bounds=[(bot/1000,.8)]*n+[(0,1),(0,1),(None,None)],options=dict(ftol=1.e-8,maxiter=45))
        y=o.x
    return c,np.rint(y[:-1]*1000000).astype(int).tolist()+np.rint(x*1000).astype(int).tolist()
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
    if calls>20000:return np.sqrt(np.maximum(X,0))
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
  for turn in range(120):
    tried.append(seq)
    test=trial(seq) if turn else [((U0*P/H,)*n,(floor(F*(cosq(P/H)-ERR)),)*n)]
    if turn==1:test=[((V0*P/J,)*n,(floor(F*(cosq(P/J)-ERR)),)*n)]
    opt=options(test[0],box,base,turn+1 if turn<2 else 0,False)
    if min(seq[:n])<-cap*1000:
        sign=[floor(F*(sinq(u-U0*P/H)-ERR))for u in test[0][0]]
        if minimum(sign,box)<0:opt+=options(test[1],box,base,False,1)
    if max(seq[:n])>cap*1000:
        sign=[floor(F*(sinq(V0*P/J-u)-ERR))for u in test[0][0]]
        if minimum(sign,box)<0:opt+=options(test[2],box,base,False,2)
    print(turn,len(opt),seq,flush=True)
    if not opt:print("PASS",z,upper,calls,flush=True);return True
    groups.append([(assign(v),v)for v in opt])
    x=go([],list(range(len(groups))))
    if isinstance(x,int):
        assert x==0
        print("PASS",z,upper,calls,flush=True);return True
    if turn<2:continue
    c,seq=tune(x)
    print(round(c,6),calls,flush=True)
    if turn<=1:seq=[0]*n;continue
    if c<.00001 or seq in tried:print(x);break
    if calls>20000:break
  print("OPEN",z,upper,calls,flush=True)
  return False





if __name__=="__main__":
    import sys
    index=3
    a=int(sys.argv[1])

    from math import ceil
    kup=[2000,1820,1300,2000][index]
    sides=[(11,13,12,13,262),(7,9,11,12,286),(3,5,9,10,350),(7,7,9,7,350)][index]
    rows=[[(800,609),(840,543),(820,490),(840,447),(820,409)],[(800,609),(800,543),(800,490),(800,459),(800,409)],[(800,609),(820,547),(800,490),(800,446),(820,409)],[(800,609),(800,543),(820,490),(780,485),(820,409)]][index]
    setup(13,sides,[(i,w,c,ceil(1000*(1000000-w*w)/(1000-c)**2))for i,(w,c)in enumerate(rows,8)],negative=-750)
    L=[
      [1000,976,948,925,898,877,851,829,805,785,650,390,0],
      [1000,977,955,932,911,890,870,850,827,710,710,0,0],
      [1000,977,955,933,910,765,765,765,765,0,0,0,0],
      [1000-i*20 for i in range(6)]+[795,580,375,0,0,0,0]][index]
    l,h=[0,180,270,375,525,700,1000][a:a+2]
    limits[12]=h
    L[:12]=[max(z,l)for z in L[:12]]
    assert adaptive(L,[{11:260},{},{},{7:215,8:205}][index],0,min(790,h))
