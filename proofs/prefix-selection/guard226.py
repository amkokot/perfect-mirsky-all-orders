from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import pair74 as m
from price81 import guard,Q
from scipy.optimize import minimize
import numpy as np
from math import cos,pi
P=m.P
F=m.F
err=m.ERR
b=P/18
L13=[1000,989,979,968,958,949,939,929,920,910,901,891,886,780,725,500,422,422]
L14=L13[:12]+[844,844,741,528,422,422]
L15=L13[:12]+[807,807,807,570,422,422]
def dp(L,U,s):
    lo=[Q(x,1000)**2 for x in L]
    hi=[Q(x,1000)**2 for x in U]
    if any(v>w for v,w in zip(lo,hi)):return True
    y=Q(s,1000)
    R=[m.floor(F*(m.cosq(b)-err))]*14+[m.floor(F*((m.cosq(b)-err)*(m.cosq(y)-err)+Q(99,1000)*(m.sinq(y)-err)))]*4
    best=[0]
    for j in range(1,19):
        opts=[]
        for i in range(j):
            l=j-i
            T=l*11*b+(j-max(14,i))*y if j>14 else l*11*b
            v=min(abs(T-2*k*P) for k in range(10))
            def bound(d):
                return sum((r-c)*(a if r>=c else u) for r,c,a,u in zip(R[i:j],d,lo[i:j],hi[i:j]))
            val=bound([m.ceil(F*(m.cosq(v/l)+err))]*l)
            if (not s or j<=14) and l%3==0:val=max(val,0)
            if l>=3 and best[i]+val<=F//100 and (val!=0 or best[i]<0):
                bounds=[(float(a),float(u)) for a,u in zip(lo[i:j],hi[i:j])]
                def obj(x):
                    d=np.asarray(m.propose(x,v))
                    q=(np.asarray(R[i:j])-d)/F
                    return q@x,q
                u=minimize(obj,np.array([a for a,_ in bounds]),jac=True,bounds=bounds,method="L-BFGS-B",tol=1e-11)
                d=m.propose(u.x,v)
                assert m.positive(d,v)
                val=max(val,bound(d))
            opts.append(best[i]+val)
        best.append(min(opts))
    if best[-1]<0:print("short",L[12],L[14],s,float(best[-1]/F),flush=True)
    return best[-1]>=0
assert (m.cosq(b)-err)*(m.sinq(b-2*P*Q('.56')/48)-err)>Q(99,1000)
guard(18,12,L15[:15],720,'.128','.23','.35','.58',Q(-1,2),Q(3,8),0)
assert dp(L15,[1000]*17+[720],0)
for L in [L13,L14]:
    guard(18,12,L[:15],720,'.194','.215','.53','.56',Q(-1,2),Q(3,8),0)
    for k in range(L[14],807,6):
        U=[1000]*13+[k+6+105]+[k+6]*3+[720]
        A=L[:14]+[k]+L[15:]
        s=(11 if k<741 else 8) if L==L13 else 7
        if k>=778:s=0
        assert dp(A,U,s),(k,s)
    assert dp(L[:14]+[807]+L[15:],[1000]*17+[720],0)
print("PASS")
