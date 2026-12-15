"""One missing row. Pure integer and rational replay, requires assertions."""
from fractions import Fraction as Q
from math import factorial
from itertools import combinations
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
    c=lower(cos(p)-E)
    b=c-T/scale
    w=G/min(gap.values())
    assert b>0
    angle=3*p if d==H else 2*P/d-p
    eta=(c-upper(cos(angle)+E))/d
    assert eta>0 and (eta+b/d)**2>w*Q(d-1,d)
    if d!=H:
        assert (2*eta)**2>w
        assert b*b>G*sum(1/v for v in gap.values())
        count=0
    else:
        assert d>=3
        f=G/min(gap[k]for k in range(2,d))
        assert c>eta and eta**2>f*(1-(c-eta)**2)
        assert (2*b/d)**2>w*Q(d-2,d)
        cn=[upper(cos(2*i*P/d)+E)for i in range(d)]
        for h in range(d):
            D=0
            for k,g in gap.items():
                terms=[(k*(i+a+int(i>h)*s)-i)%d for i in range(1,d)] if s==1 else [
                       (k*(i+a+int(i<=h)*s)-i)%d for i in range(1,d)]
                D+=sum(cn[(x-y)%d]for x in terms for y in terms)/g
            assert b*b>G*D
        count=d
    print("PASS",d,e,int(scale*1000),count)
if __name__=="__main__":
    check(2,8,9,-1,1,9500,1540,3200,9377,8100)
    check(3,9,7,-1,1,9520,1820,2800,9483,7300)
    check(3,9,8, 1,1,9590,1440,2800,9509,7550)
    check(4,8,7, 1,1,9580,1240,2100,9546,6150)
    check(4,8,9,-1,1,9700,800,2800,9515,6950)
    check(5,5,8,-1,2,9630,540,1200,9617,2800)
    check(5,5,7, 1,2,9540,680,2150,9445,2400)
    check(5,5,9, 1,1,9700,430,240,9702,1700)
    check(5,5,6,-1,1,9420,900,3400,9128,1700)
