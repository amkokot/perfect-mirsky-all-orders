"""Short cycles. Pure integer and rational replay, requires assertions."""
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
def check(d,H,e,s,a,r,u,delta,A,T):
    r,u,delta,A,T=[Q(x,10000)for x in (r,u,delta,A,T)]
    p=P/H;q=P/e;v=2*q/d;t=2*a*P/d;psi=t+s*delta
    for angle,val in [(u,r),(delta,A)]:
        assert 0<angle<p
        assert (cos(p)*sin(angle+q-v)+cos(q)*sin(p-angle)>val*sin(p+q-v)+20*E)
    tilt=Q('.15') if e==6 else Q(0)
    z=[lower(r**k*(cos(tilt if k==4 else Q(0))-E)) if k else Q(1)for k in range(d)]
    for j in range(5):
        h=max(r,lower((cos(q)-E)/(cos(q-v*(5-j)/5)+E)))
        X=[h**k*(cos(tilt if k==4 else Q(0))-E) if k else Q(1)for k in range(d)]
        for i,k in combinations(range(d),2):
            lo=[(k-i)*(t+s*v*ell/5)+(tilt if k==4 else 0)for ell in (j,j+1)]
            assert lo[0]//(2*P)==lo[1]//(2*P)
            B=max(cos(x) for x in lo)+E
            diff=X[i]*X[k]-B
            assert diff>0 and diff**2>(1-X[i]**2)*(1-X[k]**2),(e,j,i,k)
    assert z[-1]*(z[-1]-T)>d*(1-A)
    assert all(cos(psi-2*P*k/h)+E<A for h in range(1,d)for k in range(h))
    G=upper(cos(delta)+E)-A
    gap={k:A-upper(cos(t*k-psi)+E)for k in range(d) if k!=1}
    assert G>0 and min(gap.values())>0
    mass=sum(x*x for x in z)/d
    scale=next(Q(x,1000)for x in range(1000,0,-1)if Q(x,1000)**2*(1+G/min(gap.values()))<=mass)
    gamma=t+s*p
    cost=[upper(cos(2*i*P/d-gamma)+E)for i in range(d)]
    cn=[upper(cos(2*i*P/d)+E)for i in range(d)]
    tight=0;good=0
    for m in range(d+1):
        for rows in combinations(range(d),d-m):
            for cols in permutations(range(d),d-m):
                pairs=list(zip(rows,cols))
                if not m and all((j-i)%d ==a for i,j in pairs):
                    assert len(set((j-i)%d for i,j in pairs))==1
                    tight+=1
                    continue
                b=lower(cos(p)-E)-sum(cost[(j-i)%d]for i,j in pairs)/Q(d)-m*T/(d*scale)
                D=0
                for k,g in gap.items():
                    terms=[(k*j-i)%d for i,j in pairs]
                    D+=sum(cn[(x-y)%d]for x in terms for y in terms)/(d*d*g)
                assert b>0 and b*b>G*D,(e,m,rows,cols,float(b),float(G*D))
                good+=1
    assert tight==1
    print("PASS",e,[int(x*1000)for x in z],int(scale*1000),good,tight)
if __name__=="__main__":
    check(2,8,9,-1,1,9500,1540,3200,9377,8100)
    check(3,9,7,-1,1,9520,1820,2800,9483,7300)
    check(3,9,8, 1,1,9590,1440,2800,9509,7550)
    check(4,8,7, 1,1,9580,1240,2100,9546,6150)
    check(4,8,9,-1,1,9700,800,2800,9515,6950)
