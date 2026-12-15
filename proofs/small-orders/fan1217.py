"""Generate all switch graphs on the union of the two cycles. No PM credit."""
from fractions import Fraction as Q
from math import gcd
from pathlib import Path
assert __debug__
def endpoints(d,e):
    pairs=[tuple(sorted((Q(i,d),Q(j,e)))) for i in range(1,d//2+1)
             for j in range(1,e//2+1) if abs(i*e-j*d)==1]
    assert len(pairs)==1
    return pairs[0]
def ancestors(n,x,y):
    u,v=x.denominator,y.denominator
    U=n//u*u; V=n//v*v
    assert u+v>n and (y-x)*u*v==1
    assert y-Q(1,2*V)<x+Q(1,2*U)
    A=[Q(i,h) for h in range(1,u+1) for i in range(h+1)
       if gcd(i,h)==1 and y-Q(1,V)<Q(i,h)<=x]
    B=[Q(j,k) for k in range(1,v+1) for j in range(k+1)
       if gcd(j,k)==1 and x+Q(1,U)>Q(j,k)>=y]
    return [(p,q)for p in A for q in B if (q-p)*p.denominator*q.denominator==1]

def orbit(t,g,r,side):
    path=[];x=0
    while x%t not in path:
        path.append(x%t)
        x+=g+int((x%t==0 and side) or 0<x%t<r)
    if x%t:return None,None
    return Q(x,t*len(path)),path

def patterns(n,p,q):
    h,k=p.denominator,q.denominator
    for t in range(max(h,k),min(n,h+k-1)+1):
        g=int(t*p)
        if t*q>g+1:continue
        matches=0
        for r in range(1,t+1):
            a,A=orbit(t,g,r,0);b,B=orbit(t,g,r,1)
            if a==p and b==q and set(A+B)==set(range(t)):
                assert len(A)==h and len(B)==k
                matches+=1
                yield t,g,r,A,B
        assert matches<=1
if __name__=="__main__":
    import runpy,contextlib,io
    with contextlib.redirect_stdout(io.StringIO()):
        top=runpy.run_path(str(Path(__file__).with_name('map1215.py')))['packet']
    assert len(top)==23
    total=0;edges=0
    for n,d,e in sorted(top,reverse=True):
        x,y=endpoints(d,e)
        W=ancestors(n,x,y)
        groups=[(p,q,list(patterns(n,p,q)))for p,q in W]
        count=sum(len(g)for p,q,g in groups)
        print(n,(d,e),count,' '.join(f'{p}--{q}({len(g)})'for p,q,g in groups))
        total+=count;edges+=len(groups)
    print("tasks, edges, patterns",len(top),edges,total)
