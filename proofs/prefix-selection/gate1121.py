"""Vertex-to-column inequalities at seven vertices. Assertions required."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[name]='1'
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
from scipy.optimize import linprog
import warnings
warnings.filterwarnings("ignore")
assert __debug__
F=10**9
P=Q(3141592653589793,10**15)
eta=Q('.451252')
E=Q(1,10**13)
def cos(x):
    assert abs(x)<1
    from math import factorial
    return sum((-1)**i*x**(2*i)/factorial(2*i)for i in range(10))
def sin(x):
    assert abs(x)<1
    from math import factorial
    return sum((-1)**i*x**(2*i+1)/factorial(2*i+1)for i in range(10))
def up(x):
    return int(-((-x)//1))
def line(terms,rhs):
    z=[0]*21
    for i,c in terms.items():
        a=round(c*F)
        z[i]=a
        rhs+=abs(Q(a,F)-c)
    return z,up(F*rhs)
@lru_cache(None)
def lines():
    M=[]
    for i in range(7):
        M.append(line({i:1,(i+4)%7:-1},Q('.01919')))
    for k in range(25,63):
        x=Q(k,100)
        t=(sin(x)+E)/(cos(x)-E)
        y=(cos(x)+E)/(cos(eta)-E)
        z=(y-1)/(y+1)
        assert abs(z)<Q(1,10)
        h=2*sum(z**j/j for j in [1,3,5,7,9,11])+E
        for i in range(7):
            M.append(line({i:1,(i+1)%7:-1,i+7:-t,(i+1)%7+7:t},t*(x+eta-2*P/7)+h+10*E))
    for k in (-1,1):
        M.append(line({i+14:k for i in range(7)},0))
    return M
def test(mx,j,target):
    q=Q('.926')
    calls=0
    base=lines()
    l=[-70]*7+[-180]*14
    u=[0]*7+[180]*14
    l[mx]=0
    c=Q(900968867,F)
    s=Q(433883739,F)
    assert c<cos(P/7)-E and abs(s-sin(P/7))<Q(1,F)-E
    def go(l,u,depth):
        nonlocal calls
        calls+=1
        data=base.copy()
        for i in range(7):
            a,b=Q(l[7+i],1000),Q(u[7+i],1000)
            if b<=0:
                data.append(line({i+14:1,i+7:-q},0))
                data.append(line({i+14:-1,i+7:1},0))
            elif a>=0:
                data.append(line({i+14:1,i+7:-1},0))
                data.append(line({i+14:-1,i+7:q},0))
            else:
                data.append(line({i+14:1,i+7:-(b-q*a)/(b-a)},-a*b*(1-q)/(b-a)))
                data.append(line({i+14:-1,i+7:(q*b-a)/(b-a)},-a*b*(1-q)/(b-a)))
        a,b=Q(l[7],1000),Q(u[7],1000)
        costs={0:c,7:-c*(a+b)/2,14:s}
        for k in range(1,j+1):costs[k+14]=2*s
        row,bound=line(costs,target-c*(1+a*b/2)+Q(20,F))
        M,d=zip(*data)
        res=linprog(np.array(row)/F,A_ub=np.asarray(M)/F,b_ub=np.asarray(d)/F,
                    bounds=list(zip(np.array(l)/1000,np.array(u)/1000)),method="highs-ds",options={"threads":1})
        if not res.success:
            T=np.c_[np.asarray(M)/F,-np.ones(len(M))]
            res=linprog(np.r_[np.zeros(21),1.],A_ub=T,b_ub=np.asarray(d)/F,
                        bounds=list(zip(np.array(l)/1000,np.array(u)/1000))+[(None,None)],method="highs-ds",options={"threads":1})
            assert res.success
            row,bound=[0]*21,0
        z=[v*F for v in row];r=F*bound
        for g,y,p in zip(M,d,-res.ineqlin.marginals):
            w=max(0,round(float(p)*F))
            if w:
                for k,v in enumerate(g):z[k]+=w*v
                r+=w*y
        if sum(v*(h if v<0 else l0)for l0,h,v in zip(l,u,z))>1000*r:return
        x=res.x
        w=x[7:14];v=x[14:]
        cost=np.array(row)/F
        gain=cost[14:]*(np.where(cost[14:]*w>0,float(q)*w,w)-v)
        gain[0]+=(x[7]-float(a))*(float(b)-x[7])*float(c)/2
        i=int(gain.argmax())+7
        p=0 if l[i]<0<u[i] else (l[i]+u[i])//2
        assert depth>0 and l[i]<p<u[i],(mx,j,res.fun-bound/F)
        go(l,u[:i]+[p]+u[i+1:],depth-1)
        go(l[:i]+[p]+l[i+1:],u,depth-1)
    go(l,u,14)
    return calls
if __name__=="__main__":
    assert cos(Q('.18'))-E>Q('.98')
    assert Q('.932')*(1-Q('.18')**2/6)>Q('.926')
    assert 6*(2*eta-2*P/7)+Q('.07')/Q('.4846')<Q('.18')
    counts=[sum(test(mx,j,Q('.765'))for mx in range(7))for j in range(7)]
    print("PASS",counts,sum(counts))
