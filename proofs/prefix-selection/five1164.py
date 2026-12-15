"""Five active labels. Pure integer and rational replay, requires assertions."""
from fractions import Fraction as Q
from math import factorial
from itertools import combinations, permutations
from functools import lru_cache
assert __debug__
P=Q(3141592653589793,10**15)
E=Q(1,10**11)
F=10**9
@lru_cache(None)
def cos(x):
    x=(x+P)%(2*P)-P
    return sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(16))
def sin(x):return cos(P/2-x)
def upper(x):return Q(-((-x*F)//1),F)
def lower(x):return Q((x*F)//1,F)
def check(e,s,a,r,u,delta,A,T):
    r,u,delta,A,T=[Q(x,10000)for x in (r,u,delta,A,T)]
    p=P/5;q=P/e;v=2*q/5;t=2*a*p;psi=t+s*delta
    for angle,val in [(u,r),(delta,A)]:
        assert 0<angle<p
        assert (cos(p)*sin(angle+q-v)+cos(q)*sin(p-angle)>val*sin(p+q-v)+20*E)
    tilt=Q('.15') if e==6 else Q(0)
    z=[lower(r**k*(cos(tilt if k==4 else Q(0))-E)) if k else Q(1)for k in range(5)]
    for j in range(5):
        h=max(r,lower((cos(q)-E)/(cos(q-v*(5-j)/5)+E)))
        X=[h**k*(cos(tilt if k==4 else Q(0))-E) if k else Q(1)for k in range(5)]
        for i,k in combinations(range(5),2):
            lo=[(k-i)*(t+s*v*ell/5)+(tilt if k==4 else 0)for ell in (j,j+1)]
            assert lo[0]//(2*P)==lo[1]//(2*P)
            B=max(cos(x) for x in lo)+E
            diff=X[i]*X[k]-B
            assert diff>0 and diff**2>(1-X[i]**2)*(1-X[k]**2),(e,j,i,k)
    assert z[4]*(z[4]-T)>5*(1-A)
    assert all(cos(psi-2*P*k/h)+E<A for h in range(1,5)for k in range(h))
    G=upper(cos(delta)+E)-A
    gap={k:A-upper(cos(t*k-psi)+E)for k in (0,2,3,4)}
    assert G>0 and min(gap.values())>0
    mass=sum(x*x for x in z)/5
    scale=next(Q(x,1000)for x in range(1000,0,-1)if Q(x,1000)**2*(1+G/min(gap.values()))<=mass)
    gamma=t+s*p
    cost=[upper(cos(2*i*p-gamma)+E)for i in range(5)]
    cn=[upper(cos(2*i*p)+E)for i in range(5)]
    tight=0;good=0
    for m in range(6):
        for rows in combinations(range(5),5-m):
            for cols in permutations(range(5),5-m):
                pairs=list(zip(rows,cols))
                if not m and all((j-i)%5 in (a,(a+s)%5)for i,j in pairs):
                    assert len(set((j-i)%5 for i,j in pairs))==1
                    tight+=1
                    continue
                b=lower(cos(p)-E)-sum(cost[(j-i)%5]for i,j in pairs)/Q(5)-m*T/(5*scale)
                D=0
                for k,g in gap.items():
                    terms=[(k*j-i)%5 for i,j in pairs]
                    D+=sum(cn[(x-y)%5]for x in terms for y in terms)/(25*g)
                assert b>0 and b*b>G*D,(e,m,rows,cols,float(b),float(G*D))
                good+=1
    assert (good,tight)==(1544,2)
    print("PASS",e,[int(x*1000)for x in z],int(scale*1000),good,tight)
if __name__=="__main__":
    check(8,-1,2,9630,540,1200,9617,2800)
    check(7, 1,2,9540,680,2150,9445,2400)
    check(9, 1,1,9700,430,240,9702,1700)
    check(6,-1,1,9420,900,3400,9128,1700)
