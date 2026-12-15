"""Rank-dependent direction proof for the order-14 (3,13) chamber. Exploratory until all required domains pass."""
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


    for k,w,c,r in [(10,790,490,1450),(10,770,535,1890),(11,800,459,1240),(12,770,434,1280),(12,780,409,1130),(13,790,378,980)]:
        assert c*1000<w*w and r*(1000-c)**2>=1000*(1000000-w*w)
        add({k-1:1,k:-Q(r,1000),0:-Q(w,1000)**2})
    lo,hi=L[11],Q(top,1000)
    U[10]=Q(740,1000)
    d=Q(gmin,1000)
    U[11:]=[hi,hi-d,hi-d]
    assert lo>=d
    if d:
        slope=1-2*d/(lo+hi)
        add({12:1,11:-slope,0:slope*hi**2-(hi-d)**2})
        for b,s in [([33,27,24,21][band],220),([40,36,34,31][band],200)]:
            if gmin<=s+b:continue
            p=Q(b,gmin-s)
            R=d*p
            c=Q(134,100)*(1-p)-Q(18,1000)
            if c<=0:continue
            for z in range(5,175,10):
                h=Q(z,1000)
                add({12:c*c,13:-4-2*R/h,0:-R*R-2*R*h})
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
        if t==14 and len(test)>=3:
            u,w,r=test[1][l];v[0]+=u;v[12]+=w;v[13]+=r
        T,c=block(test,l,t)
        if small and t-l>1:c=ceil(F*(cosq(P-T/(t-l))+ERR))
        d=None if small or z is None else propose(z[l:t],T)
        for k in range(l,t):v[k]-=c if d is None else d[k-l]
    return v
def options(test,box,base,first,excluded):
    constraints=[]
    if excluded:
        test=(test[0],test[1],excluded,test[-1])
        if excluded==1:sign=[floor(F*(sinq(u-7*P/12)-ERR))for u in test[0]]
        else:sign=[floor(F*(sinq(9*P/13-u)-ERR))for u in test[0]]
        constraints.append(sign)

    dp=[0];g={}
    for j in range(1,15):
        for i in range(j):
            T,c=block(test,i,j)
            for small in [False]:

                if small and j-i>1:c=ceil(F*(cosq(P-T/(j-i))+ERR))
                g[i,j,small]=minimum([v-c for v in test[-1][i:j]],box[i:j])
                if j==14 and len(test)>=3:
                    u,w,r=test[1][i]
                    g[i,j,small]+=u*F+w*box[12][0]+r*box[13][1]
        dp.append(min(dp[i]+g[i,j,k] for i in range(j) for k in [False,True] if (i,j,k) in g))
    def generate(j,r,path):
        if not j:
            if first==1 and all((7*(t-l))%24>=(t-l) and (7*(t-l))%24<=24-(t-l)for l,t,_ in path):return
            if first==2 and all((9*(t-l))%26>=(t-l) and (9*(t-l))%26<=26-(t-l)for l,t,_ in path):return
            item=(test,path)
            if item not in learned:learned[item]=[form(*item)]+constraints
            if not infeasible(base,box,[item]):yield item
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
    a,b,d,e,cap,C0,S0=(7,9,12,13,171,982797,14723)
    B1=(Q(a,d)+Q(b,e))*P/2
    D=B1-a*P/d
    assert D>Q(cap,1000)
    for t,h in [(-D,d),(D,e)]:
        assert cosq(P/h)-ERR>Q(C0,10**6)*(cosq(t)+ERR)+Q(S0,10**6)*sinq(t)+ERR
    block.cache_clear()

def trial(seq):
    if len(seq)==14:seq=seq+[0]+[1]*14
    assert len(seq)==29 and seq[14]>=0
    omega=Q(seq[14],10**6)
    cuts=[Q(max(w,20),1000)for w in seq[15:]]
    seq=seq[:14]
    lo=Q(low-gmax,1000);hi=Q(top-gmin,1000)
    assert 0<lo<=hi
    credit=[(0,0,0)]*12+[
        (floor(F*omega*lo*hi/(lo+hi)),floor(F*omega/(lo+hi)),0),
        (floor(F*omega*(1-Q(733,1000)*cuts[13]/2)),0,floor(-F*omega*Q(733,1000)/(2*cuts[13])))]
    credit[12]=(credit[12][0]+floor(F*omega),credit[12][1],0)
    def targetrow(f):
        v=[f(Q(x,1000000))for x in seq]
        v[0]+=floor(-F*omega*(1+cuts[13]/2))
        v[13]+=floor(-F*omega/(2*cuts[13]))
        return tuple(v)

    assert len(seq)==14 and -1100000<=min(seq) and max(seq)<=800000
    def target(x):
        return floor(F*(Q(C0,10**6)*(cosq(x)-ERR)+Q(S0,10**6)*sinq(x)-ERR))
    def side(x):
        u=x+B1-7*P/12
        assert -1<u<1
        return floor(F*((cosq(P/12)-ERR)*(cosq(u)-ERR)+Q(225,1000)*(sinq(u)-ERR)))
    def right(x):
        u=9*P/13-B1-x
        assert -1<u<Q(14,10)
        return floor(F*((cosq(P/13)-ERR)*(cosq(u)-ERR)+Q(242,1000)*(sinq(u)-ERR)))
    return [(tuple(B1+Q(x,1000000) for x in seq),tuple(credit),targetrow(f)) for f in (target,side,right)]
def tune(x):
    bonus=np.array([(x[12]-x[13] if i==12 else -1.733*x[13] if i==13 else -x[13]-1) if j==14 else 0 for j in range(1,15) for i in range(j)])
    z=x*x
    arcs=[(i,j)for j in range(1,15) for i in range(j)]
    U=np.array([[int(i<=k<j) for k in range(14)]for i,j in arcs])
    V=np.maximum(1e-10,z)
    W=[]
    for i,j in arcs:
        q=V[i:j][list(cycle(j-i))]
        w=np.sqrt(q*np.roll(q,1))
        w.sort()
        W.append(np.pad(w,(0,14-len(w))))
    W=np.array(W)
    C=W[:,0,None]/np.maximum(1.e-12,W)
    C[W==0]=0
    C[:,0]=0
    def objective(y):
        omega=y[-1];x=y[:-1]
        phi=float(B1)+x
        c=C0/10**6
        s=S0/10**6
        target=c*np.cos(x)+s*np.sin(x)
        var=(s*np.cos(x)-c*np.sin(x))*z
        dx=phi-7*pi/12
        side=np.cos(pi/12)*np.cos(dx)+.225*np.sin(dx)
        vart=(.225*np.cos(dx)-np.cos(pi/12)*np.sin(dx))*z
        dr=9*pi/13-phi
        right=np.cos(pi/13)*np.cos(dr)+.242*np.sin(dr)
        vr=(np.cos(pi/13)*np.sin(dr)-.242*np.cos(dr))*z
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
        return score+omega*bonus,np.c_[slope,bonus],np.array([z@(side-target),z@(right-target)]),np.c_[np.array([vart-var,vr-var]),np.zeros(2)]
    paths=[]
    y=np.zeros(16)
    for it in range(40):
        cost,grad,extra,add=objective(y[:-1])
        dp=[(0,[])]
        for j in range(1,15):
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
        o=minimize(lambda y:-y[-1],y,method='SLSQP',constraints=[dict(type='ineq',fun=con,jac=jac)],bounds=[(-1.10,.8)]*14+[(0,1),(None,None)],options=dict(ftol=1.e-8,maxiter=45))
        y=o.x
    return c,np.rint(y[:-1]*1000000).astype(int).tolist()+np.rint(x*1000).astype(int).tolist()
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
    if calls>24000:return np.sqrt(np.maximum(X,0))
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
  for turn in range(140):
    tried.append(seq)
    test=trial(seq) if turn else [((7*P/12,)*14,(floor(F*(cosq(P/12)-ERR)),)*14)]
    if turn==1:test=[((9*P/13,)*14,(floor(F*(cosq(P/13)-ERR)),)*14)]
    opt=options(test[0],box,base,turn+1 if turn<2 else 0,False)
    if min(seq[:14])<-171000:
        sign=[floor(F*(sinq(u-7*P/12)-ERR))for u in test[0][0]]
        if minimum(sign,box)<0:opt+=options(test[1],box,base,False,1)
    if max(seq[:14])>171000:
        sign=[floor(F*(sinq(9*P/13-u)-ERR))for u in test[0][0]]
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
    if turn<=1:seq=[0]*14;continue
    if c<.000001 or seq in tried:print(x);break
    if calls>24000:break
  print("OPEN",z,upper,calls,flush=True)
  return False




if __name__=="__main__":
    import sys
    index,side=divmod(int(sys.argv[1])+9,3)
    band,k=divmod([4,5,8,9,12][index],4)
    low,top=[458,520,565,605,720][band:band+2]
    gmin,gmax=[228,278,300,335,1000][k:k+2]
    setup()
    L=[1000,982,965,941,924,908,887,871,856,766,max(573,low),low,max(0,low-gmax),0]
    assert adaptive(L,[1000,195,180,gmax,1000],*[75,100,130,170][side:side+2])
