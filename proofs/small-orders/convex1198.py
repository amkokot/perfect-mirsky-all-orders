"""Convex-order proof on common angular domains. Use python3 -I -B."""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[v]='1'
import numpy as np
from scipy.optimize import linprog,OptimizeWarning
from scipy.sparse import csr_matrix
from itertools import permutations
import sys,warnings
warnings.filterwarnings("ignore",message="Unrecognized options.*",category=OptimizeWarning)
assert __debug__
W=100800
D=10**7
A,B=-7483989,6075153
P=3141592653589793
# Exact degree sixteen and fixed-point trigonometric table.
def cosine(i):
    d=W*10**15
    a=(2*P*i)**2
    b=d*d
    p=v=1
    for j in range(8,0,-1):
        v*=b*(2*j)*(2*j-1)
        p=v-a*p
    return p*D//v
seq=[cosine(i) for i in range(W//4+1)]
half=seq+[-x for x in seq[-2::-1]]
cx=np.array(half+half[-2:0:-1],dtype=np.int64)
sy=np.roll(cx,W//4)
assert len(cx)==W and max(abs(cx))<=D
tw=(cx*A-sy*B)//D
cut=np.array([250,500,700,780,810,845,875,900,930,950,965])*10000
M=36
ends=np.repeat(cut,M)
offset=np.tile(np.arange(M)*(W//M),len(cut))
E=5000 # complex disk radius E/D
slack=5 # rank radius uncertainty in thousandths
def span(x):return (x-slack,min(x+slack,1000))
def tables(i,x):
    return [np.minimum(t[i]*a//1000,t[i]*b//1000) for t in (cx,-cx,sy,-sy) for a,b in (span(x),)]
def diff(j,k,x):
    def term(u):
        return np.maximum(0,(tw[j]-E)*u//1000-k)-np.maximum(0,cx[j]*u//1000-k)
    a,b=span(x)
    return np.minimum(term(a),term(b))
def prices(i,x):
    idx=(i[None,:]-offset[:,None])%W
    return np.vstack([diff(idx,ends[:,None],x),*tables(i,x)])
def check(weights,i,x):
    # Evaluate a nonnegative combination on the whole discrete interval.
    out=np.zeros(len(i),dtype=np.int64)
    for k in np.flatnonzero(weights):
        if k<len(ends):
            j=(i-offset[k])%W
            val=diff(j,ends[k],x)
        else:
            val=tables(i,x)[k-len(ends)]
        out+=weights[k]*val
    return out
def solve(row):
    x=[1000,*row,845,810,632,125]
    calls=0
    arcs=[np.array([0],dtype=np.int64)]
    seen=arcs.copy()
    p,q=D,0
    for j in range(1,5):
        p,q=(p*A-q*B)//D,(q*A+p*B)//D
        # The first five angular caps are pairwise disjoint.
        assert p*p+q*q>((845+slack)*10000+4*E+50)**2
        ok=(p*cx+q*sy+(600+j*E)*D>=p*p+q*q)
        assert not any(ok[z].any() for z in seen)
        seen.append(np.flatnonzero(ok))
        i=np.flatnonzero((p*cx+q*sy)*span(x[j])[1]+(600+j*E)*D*1000>=(p*p+q*q)*1000)
        arcs.append(i)
    arcs.extend([np.arange(W)]*4)
    def visit(arcs,depth=0):
        nonlocal calls
        calls+=1
        if calls>500 or depth>23:return False
        if any(len(z)==0 for z in arcs):return True
        active=[np.unique(np.r_[z[::1400],z[-1]])for z in arcs]
        for it in range(8):
            grid=np.hstack([prices(z,u) for z,u in zip(active,x)])
            m=grid.shape[1]
            eq=np.repeat(np.eye(9),[len(z) for z in active],axis=1)
            res=linprog(np.r_[np.zeros(m),1],A_ub=csr_matrix(np.c_[grid/D,-np.ones(len(grid))]),
                b_ub=np.zeros(len(grid)),A_eq=csr_matrix(np.c_[eq,np.zeros(9)]),b_eq=np.ones(9),
                bounds=[(0,None)]*m+[(None,None)],method="highs-ds",options={"threads":1})
            assert res.success
            if res.fun<=.00064:break
            w=np.maximum(0,np.rint(-res.ineqlin.marginals*D).astype(np.int64))
            assert 0<sum(map(int,w))<=2*D
            cost=[check(w,z,u) for z,u in zip(arcs,x)]
            if sum(int(v.min()) for v in cost)>9*700*sum(map(int,w)):return True
            active=[np.unique(np.r_[g,z[v.argmin()]]) for g,z,v in zip(active,arcs,cost)]
        def size(j):
            z=arcs[j]
            return x[j]*min(len(z),W//2)
        j=max(range(1,9),key=size)
        mid=len(arcs[j])//2
        return all(visit(arcs[:j]+[z]+arcs[j+1:],depth+1) for z in (arcs[j][:mid],arcs[j][mid:]))
    result=visit(arcs)
    print(row,calls,result,flush=True)
    return result
if __name__=="__main__":
    i=int(sys.argv[1])
    row=sorted(set(permutations((1000,1000,965,965))))[i]
    done=solve(row)
    print('PASS' if done else 'OPEN',i)
    assert done
