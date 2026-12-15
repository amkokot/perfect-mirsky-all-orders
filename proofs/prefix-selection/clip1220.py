"""Rigorous intervals in endpoint chord coordinates. No angular sampling."""
import contextlib,io,runpy,sys
from pathlib import Path
from fractions import Fraction as Q
assert __debug__
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from overlap1220 import P,eps,cos,excluded,endpoints,ancestors,patterns
F=10**8
def up(a):return (-(-a*F//1))
def down(a):return a*F//1
def clip(n,d,e,a,b,t):
    x,y=endpoints(d,e)
    h,k=a.denominator,b.denominator
    U=n//x.denominator*x.denominator
    V=n//y.denominator*y.denominator
    L=2*y-Q(1,V);R=2*x+Q(1,U)
    def proj(f,j,z):
        A,C=cos(2*z-f),cos(Q(1,j))
        assert A>eps and C>eps
        return down((A-eps)/(C+eps)),up((A+eps)/(C-eps))
    um,up1=proj(L,V,x)
    vm,vp1=proj(R,U,y)
    assert min(um,vm)>F
    A=proj(L,V,a)[1];B=proj(L,V,b)[1]
    C=proj(R,U,a)[1];D=proj(R,U,b)[1]
    s=h+k-t-1
    E=down(2*(P*(b-a))**2*s)
    low=0;high=1000
    M=10000
    for i in range(0,M+1,5):
        j=M-i
        add=E*i*j//(M*((h-s)*j+(k-s)*i))
        denom=(F+add)*M
        l=(F*(A*i+B*j)+denom-1)//denom
        r=(F*(C*i+D*j)+denom-1)//denom
        if r<=F and um>l:
            low=max(low,1000*(um-l)*F//((up1-F)*F+(vp1-F)*l))
        if l<=F:
            high=min(high,-(-1000*(r*up1-F*F)//((vm-F)*F+(um-F)*r)))
    assert low<high
    return low,high
if __name__=="__main__":
    with contextlib.redirect_stdout(io.StringIO()):
        tasks=runpy.run_path(str(root/'map1215.py'))['packet']
    stats=[0,0,0,0]
    live=set()
    for n,d,e in sorted(tasks,reverse=True):
        x,y=endpoints(d,e)
        for a,b in ancestors(n,x,y):
            for t,*_ in patterns(n,a,b):
                if excluded(n,d,e,a,b,t):continue
                l,r=clip(n,d,e,a,b,t)
                assert (l>0 or r<1000)==((a,b)!=(x,y))
                live.add((n,d,e,a,b))
                stats[0]+=1
                stats[1]+=int(l>0 or r<1000)
                stats[2]+=int(r-l<500)
                stats[3]+=1000-r+l
                if l>0 or r<1000:print(n,d,e,a,b,t,l,r)
    assert len(live)==51 and {p[:3] for p in live}==set(tasks)
    assert stats==[137,70,8,23394]
    print("PASS",stats)
