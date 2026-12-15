"""Negative chamber at 17, prefix and first-exit checks."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import pair74 as m
from scipy.optimize import minimize
import numpy as np
from functools import lru_cache
from fractions import Fraction as Q
assert __debug__
P,F,err=m.P,m.F,m.ERR
b=P/16
@lru_cache(None)
def target(y):
    tilt=Q(y,1000)
    return m.floor(F*((m.cosq(b)-err)*(m.cosq(tilt)-err)-Q(147 if y>0 else 136,1000)*(m.sinq(tilt)+err)))
@lru_cache(None)
def rule(l,x):
    T=l*17*b+Q(x,1000)
    a=min(abs(T-2*k*P) for k in range(10))
    return a,m.ceil(F*(m.cosq(a/l)+err))
@lru_cache(12000)
def better(L,U,r,v):
    bounds=[(x/1e6,y/1e6) for x,y in zip(L,U)]
    def obj(x):
        d=np.asarray(m.propose(x,v))
        q=(np.asarray(r)-d)/F
        return q@x,q
    X=[a for a,_ in bounds]
    if any(a<b for a,b in bounds):
        X=minimize(obj,X,jac=True,bounds=bounds,method='L-BFGS-B',tol=1e-10).x
    d=m.propose(np.array(X),v)
    assert m.positive(d,v)
    return sum((a-c)*(x if a>=c else y) for a,c,x,y in zip(r,d,L,U))
def prove(L,U,y,z,tail=140):
    r=(target(y),)*13+(target(z),)*3
    a=L[-1]
    L=tuple(x*x for x in L); U=tuple(x*x for x in U)
    dp=[0]
    for j in range(1,17):
        best=10**30
        for i in range(j):
            l=j-i
            left=max(0,min(j,13)-i)
            x=left*y+(l-left)*z
            v,C=rule(l,x)
            value=sum((c-C)*(a if c>=C else u) for c,a,u in zip(r[i:j],L[i:j],U[i:j]))
            if y==z==0 and l%2==0:value=max(value,0)
            if l>=3 and dp[i]+value<min(best,0):
                value=max(value,better(L[i:j],U[i:j],r[i:j],v))
            best=min(best,dp[i]+value)
        dp.append(best)
    return best>=0

assert 16*(1-m.cosq(b)+err)<Q(308,1000)
for L,Z in [[[1000,985,970,955,940,925,910,895,880,865,850,835,820,765],625],[[1000,986,970,958,942,930,915,902,889,877,862,852,840,795],685],[[1000,986,970,958,942,930,915,902,889,877,862,852,840,830],705],[[1000,986,970,958,942,930,915,902,889,877,862,852,840,840],715],[[1000,988,973,961,947,935,920,910,896,886,870,865,860,860],735]]:
 assert prove(L+[450,450],[1000]*15+[Z],0,0)
from price81 import guard
for t,u,L,z,G in [[240,550,[1000,985,970,955,940,925,910,895,880,865,850,835,820,765],745,470],[300,550,[1000,985,970,955,940,925,910,895,880,865,850,835,820,765],725,420],[340,550,[1000,985,970,955,940,925,910,895,880,865,850,835,820,765],715,420],[370,550,[1000,986,970,958,942,930,915,902,889,877,862,852,840,795],700,410],[400,550,[1000,986,970,958,942,930,915,902,889,877,862,852,840,795],690,420],[420,550,[1000,986,970,958,942,930,915,902,889,877,862,852,840,795],685,420],[455,550,[1000,985,970,955,940,925,910,895,880,865,850,835,820,765],690,440]]:
 guard(16,8,L,z,Q(t*46,100000),Q('.27'),Q(t,1000),Q(u,1000),Q(-1,2),Q(8,17),G)

assert prove([1000,986,970,958,942,930,915,902,889,877,862,852,838,790]+[390,390],[1000]*15+[680],0,0)
assert prove([1000,985,970,955,940,925,910,895,880,865,850,835,820,765,390,390],[1000]*15+[640],0,0)
assert m.cosq(b)-err>Q('.980785')
for l in (1,3,5):
 assert l*Q('.765')**2*(m.cosq(b)-m.cosq(P/l-b)-2*err)>(14-l)*(1-m.cosq(b)+err)
guard(16,8,[1000,985,970,955,940,925,910,895,880,865,850,835,820],725,'.178','.30','.40','.60',Q(-1,2),Q(8,17),375)
guard(16,8,[1000,985,970,955,940,925,910,895,880,865,850,835,820,765],680,'.207','.246','.455','.510',Q(-1,2),Q(8,17),419)
import bridge51 as w
c=w.cs((w.P+Q(1,10**12))/17)
for j,need in zip(range(1,17,2),[138,494,1175,2077,3148,4351,5661,7058]):
 assert Q(need,1000)*(c-w.cu(w.P/j))>(17-j)*(1-c),j
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import bridge51 as w
from bridge51 import Q,P
assert __debug__
B=P+Q(1,10**12)
r=Q('.9866')
H=Q('.798')
L=P/7
tau=Q('.2444')
D=Q('.185')
for i in range(4300,5000):
    t0=Q(i,10000)
    t1=Q(i+1,10000)
    A=2*P*t0/17
    C=2*B*t1/17
    q=max(w.cs(B/16)/w.cu(P/16-B*t1/17),w.cs(B/17)/w.cu(P*t0/17))
    assert q>=r
    assert (q**-2-w.cs(C))/w.sn(A)<tau,(i,float((q**-2-w.cs(C))/w.sn(A)))
    assert w.su(C)<D
debit=14*tau**2/4
assert r*(1-debit+debit**2/2-debit**3/6)>=H
assert D**2/2<debit
eta=sum((-1)**i*tau**(2*i+1)/(2*i+1) for i in range(5))
S=28*eta-2*P
t=tau*S-S*S/28
assert S<14*tau
assert t<L**2*7/13
Z=(L-1/w.sqrt(1/(L**2-Q(13,7)*t)))*Q(14,13)
assert Z<2*(tau-tau**3/3)
G=D*(1+tau*tau)*Z
print(float(tau),float(G),float(Z))

for x,f in [(600,57),(625,62),(650,69),(675,79),(690,88),(700,96),(710,106),(720,120),(730,141)]:
 b=Q(x,1000)
 assert G*H/(H-b)<1-(1-Q(f,1000)/(1-b))**2
print("PASS")
