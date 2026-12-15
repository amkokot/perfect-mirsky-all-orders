"""Exact exclusions by one weighted chord, for the 23 open direct tasks."""
import contextlib,io,runpy,sys
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from pathlib import Path
assert __debug__
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from fan1217 import endpoints,ancestors,patterns
P=Q(3141592653589793,10**15)
eps=Q(1,10**12)
@lru_cache(None)
def cos(x):
    t=((x+1)%2-1)*P
    return sum((-1)**i*t**(2*i)/factorial(2*i)for i in range(16))
# (order, smaller denominator, larger denominator, left cycle
# length, right cycle length) -> numerator of weight over 2000.
weights={
    (13,7,9,5,2):1286,
    (13,5,9,5,4):1520,
    (13,3,11,3,5):1009,
    (12,5,8,3,5):439,
    (11,4,11,4,3):1487,
    (11,3,10,4,3):886,
    (10,4,7,4,3):1487,
    (9,5,7,3,2):1063,
    (9,3,7,4,3):886}
def slack(n,d,e,a,b,t):
    h,k=a.denominator,b.denominator
    x,y=endpoints(d,e)
    u,v=x.denominator,y.denominator
    U=n//u*u;V=n//v*v
    L=2*y-Q(1,V);R=2*x+Q(1,U)
    assert 0<R-L<1
    s=h+k-t-1
    assert 0<=s<min(h,k)
    w=Q(weights[(n,d,e,h,k)],2000)
    assert 0<w<1
    loss=2*(P*(b-a))**2*s*w*(1-w)/((h-s)*(1-w)+(k-s)*w)
    return min((1+loss)*(cos(Q(1,j))-eps)-w*cos(2*a-D)-(1-w)*cos(2*b-D)-eps
                for D,j in [(L,V),(R,U)])
def excluded(n,d,e,a,b,t):
    h,k=a.denominator,b.denominator
    return (n,d,e,h,k) in weights and slack(n,d,e,a,b,t)>0

if __name__=="__main__":
    with contextlib.redirect_stdout(io.StringIO()):
        tasks=runpy.run_path(str(root/'map1215.py'))['packet']
    assert len(tasks)==23
    counts=[0,0];cuts=[0,0];full=0;seen=set()
    for n,d,e in sorted(tasks,reverse=True):
        for a,b in ancestors(n,*endpoints(d,e)):
            h,k=a.denominator,b.denominator
            hit=True
            for t,g,r,A,B in patterns(n,a,b):
                sa=set(zip(A,A[1:]+A[:1]))
                sb=set(zip(B,B[1:]+B[:1]))
                assert len(sa&sb)==h+k-t-1
                j=int(t>max(h,k))
                counts[j]+=1
                if not excluded(n,d,e,a,b,t):
                    hit=False;continue
                gap=slack(n,d,e,a,b,t)
                assert gap>Q(8,1000)
                cuts[j]+=1
                seen.add((n,d,e,h,k))
                print(n,d,e,a,b,t,'slack in millionths >=',gap*10**6//1)
            full+=hit
    assert seen==set(weights) and counts==[53,95] and cuts==[9,2] and full==2
    print("PASS",counts,cuts,[x-y for x,y in zip(counts,cuts)],"pairs removed",full)
