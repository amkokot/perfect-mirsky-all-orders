"""Reference finite DP for JOINT-GRID.md. Run with python3 -I -S -B grid1378.py."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, permutations
from math import ceil, factorial
assert __debug__
S=10**12

@lru_cache(None)
def cosine(x):
    # x is rational, nonnegative, at most pi. Alternating remainder.
    assert 0<=x<=Q(22,7)
    return ceil(S*sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(15)))

def prices(L,U,b,c,T,charge,K):
    """Integer radii endpoints and row weights, rational angles and prices.
    T[l,h] in [0,pi] is a block distance or lower bound, inclusive indices.
    Output is an upper bound on score minus target and block charges.
    """
    n=len(L)
    assert n==len(U)==len(b)==len(c) and K>0
    assert all(v==sorted(v,reverse=True) for v in (L,U,b))
    assert min(L)>=0 and min(b)>=0 and all(x<=y for x,y in zip(L,U))
    levels=sorted(set(L+U))
    def choices(i,prev):
        return [v for v in levels if L[i]<=v<=min(prev,U[i])]
    def put(row,i,v):
        if i not in row or v>row[i]:row[i]=v
    # closed[l] keeps the radius of rank l-1 at the end of a partition.
    closed=[{} for _ in range(n+1)]
    closed[0][max(U)]=0
    for l in range(n):
        for h in range(l,n):
            D=Q(T[l,h])
            cos=[cosine(D*j/K) for j in range(K+1)]
            err=D*D*sum(b[j]*U[j] for j in range(l,h+1))/(8*K*K)
            adj=S*(err-charge[l,h])
            tab={}
            for prev,v in closed[l].items():
                for x in choices(l,prev):
                    v0=v-S*c[l]*x
                    if h==l:
                        put(closed[h+1],x,v0+adj+b[l]*x*cos[K])
                    else:
                        put(tab,(l,l,x,x,0),v0)
            for k in range(l+1,h+1):
                nxt={}
                for (s,t,prev,y,q),v in tab.items():
                    for x in choices(k,prev):
                        v0=v-S*c[k]*x
                        for z in range(K-q+1):
                            right=b[s]*x*cos[z]
                            if k==h:
                                put(closed[h+1],x,v0+adj+right+b[h]*y*cos[K-q-z])
                            else:
                                put(nxt,(k,t,x,y,q+z),v0+right)
                                put(nxt,(s,k,x,x,q+z),v0+b[k]*y*cos[z])
                tab=nxt
    return Q(max(closed[n].values()),S)

def brute(L,U,b,c,T,charge,K):
    # Enumerate ordered endpoint lists and all permutations. Relax the
    # turns on each indecomposable interval to one total as in the lemma.
    n=len(L)
    levels=set(L+U)
    best=None
    for a in product(*([v for v in levels if L[i]<=v<=U[i]] for i in range(n))):
        if list(a)!=sorted(a,reverse=True):continue
        for p in permutations(range(n)):
            l=0
            v=-S*sum(x*y for x,y in zip(a,c))
            for h in range(n):
                if max(p[:h+1])>h:continue
                D=Q(T[l,h])
                w=[b[i]*a[p[i]] for i in range(l,h+1)]
                @lru_cache(None)
                def rec(i,m):
                    if i==len(w)-1:return w[i]*cosine(D*m/K)
                    return max(w[i]*cosine(D*j/K)+rec(i+1,m-j) for j in range(m+1))
                v+=rec(0,K)+S*(D*D*sum(b[j]*U[j] for j in range(l,h+1))/(8*K*K)-charge[l,h])
                l=h+1
            if best is None or v>best:best=v
    return Q(best,S)

if __name__=='__main__':
    count=0
    for n in range(1,6):
        for seed in range(3):
            L=[int(i<2) for i in range(n)]
            U=[3-int(i>=2) for i in range(n)]
            b=[n-i if seed!=1 else 2 for i in range(n)]
            c=[Q((i*3+seed)%7,2) for i in range(n)]
            T={(i,j):Q((3*i+7*j+seed*9)%32,10) for i in range(n) for j in range(i,n)}
            charge={(i,j):Q((j-i+seed)%4-2,3) for i,j in T}
            args=L,U,b,c,T,charge,2+seed
            assert prices(*args)==brute(*args)
            count+=1
    print('PASS',count,'exact comparisons through n=5')

