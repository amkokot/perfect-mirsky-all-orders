"""Variable correction via exclusion of preserving/breaking ties."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from turn1253 import M,F,isqrt,d,u,dn,up,rt,div,inv,sq,co,si,asin,s,c,b,trig
assert __debug__
def row(p,j,g):
    a=[0]*9
    for i in range(8):
        if i<8-j:a[i]-=g[i]
        else:
            k=i
            while k!=(i+p+1)%9:a[k]+=g[i];k=(k+p)%9
    return a
def span(p,j):
    a=[0]
    for i in range(9):
        r=i*p%9
        a.append(a[-1]+18*int(r<j)+9*int(r==j)-(2*j+1))
    assert a[-1]==0
    return a[1:]
def norm(w,r,den):
    a=sorted((9*x-sum(w))**2 for x in w)
    return rt(up(sum(x*inv(v)for x,v in zip(a,r)),81*den**2))
def su(x):return x-x**3//(6*M**2)+up(x**5,120*M**4)
def cu(x):return co(x)+1+up(x**4,24*M**3)
from functools import lru_cache
@lru_cache(None)
def extconst(p,z):
    import itertools
    best=0
    for j in range(5):
        g=[2]*j+[1]+[0]*(8-j)
        for a in itertools.product((z,M),repeat=9):
            h=sum(a);t=sum(x*y for x,y in zip(g,a))
            e=[v*(r*h-t) for r,v in zip(g,a)]
            w=[];t=0
            for i in range(9):
                t+=e[i*p%9];w.append(t)
            assert t==0
            best=max(best,norm(w,[M]*9,2*h*M))
    return best
def one(p,z,x,v,w,debug=False):
    l=sum(v);r=sum(w)
    mu=up(r,9)
    V=max(up(sum(t)**2*sum(inv(q) for q in t),81*M*M)-sum(t) for t in (v,w))
    Q=sum(inv(q)for q in v)
    A=60250000 if p==-4 else 67510000
    weights=[norm(row(p,j,[1]*8),v,1) for j in range(9)]
    P=max(norm(span(p,j),v,18)for j in range(9))
    vec=[]
    for g0 in [[10,11,10,11,10,11,10,5],[10,10,10,10,10,10,10,4],[10,10,10,10,10,10,10,6],[9,11,9,11,9,11,9,4],[10]*7+[0]]:
        g=[a*10**8 for a in g0]
        vec.append((sum(g),g[-1],norm(row(p,1,g0),v,10),sum(sq(a)for a in g),sq(max(g)),max(g)))
    opts=[(a,min(a+10000000,M))for a in range(z,M,10000000)]
    def test(lo,hi,end=False,initial=False):
        t=b-lo
        st=su(t)
        T=asin(div(u(st,mu),z))
        assert T<=520000000
        Y=div(u(sq(st),V),co(T)**2//M)
        K=d(si(b-1-hi),(l-up(Y,2))//9)
        R=max(T-b+1+hi,t-K)
        assert T>=R
        H=u(r,u(A,su(hi)))
        B=u(M-co(t)-t**4//(24*M**3)+up(t**6,720*M**5),r)+up(cu(b-1-hi)*Y,2*M)+H
        if B>=3*(z-x) or B>=d(z,830000000):return 'multiple'
        if initial:return '' if B<z-x else 'initial'
        if 18*d(K,lo)<=H+2*u(cu(b-1-hi)+up(st*R,3*M),Y):return 'opposite'
        J=300000000
        for it in range(5):
            N=rt(div(H,J));X=div(N,isqrt(M*z))
            J=max(J,M//2-up(6*T*T+4*T*X+X*X,24*M))
        if B>=2*(z-x):
            q=Q-2*M
            L2=max(0,7*(b-1-hi)-u(5645751312,X)-rt(u(q,Y)))
            if 2*(z-x)+d(484000000,L2*L2//q)<=B:return 'double'
        L=max(0,min(8*(b-1-hi)+2*j*lo-u(weights[j],N) for j in [0,2,3,4,5,6,7,8]))
        for a,h in opts:
            if a-x>B:break
            q=max(8*M,Q-M*M//h)
            D=max(0,K*M//h-st)*M//cu(b-1-hi)
            Y0=max(0,Y-d(a,d(D,D)))
            j0=max(0,L-rt(u(q,Y0)))
            lam=min(600000000,div(u(970000000,div(j0,q)),z))
            assert 970000000*j0*M<=lam*z*q
            rate=970000000-u(sq(970000000),M//2+up(sq(lam),16))
            if a+d(rate,(j0*j0)//q)<=B+x:return 'partial'
            if d(484000000,max(0,8*(b-1-hi)+2*lo-u(weights[1],N)-rt(u(q,Y0)))**2//q)+a>B+x:continue
            for total,last,weight,g2,gmax,g in vec:
                Rg=max(0,d(total,b-1-hi)+2*d(last,lo)-u(weight,N))
                qg=g2+u(gmax,q-8*M)
                j1=max(0,Rg-min(rt(u(qg,Y0)),u(9*g-total+2*last,T-b+1+hi)))
                rate1=min(600000000,div(u(970000000,u(g,div(j1,qg))),z))
                if 970000000*j1*g>rate1*z*qg:continue
                k1=970000000-u(sq(970000000),M//2+up(sq(rate1),16))
                if a+d(k1,j1*j1//qg)>B+x:break
            else:return 'one'
        if not end:return '' 
        D=u(860662966,X);E=div(X,2*(s-1))
        if D+R>600000000:return 'D'
        H0=div(u(rt(V),E)+up(D*Y,2*M)+up(sq(E)*D,6*M)+up(u(rt(Y),E)*D,2*M),d(l,co(D+R)))
        W=D+H0+R
        if u(c,W)>d(z,d(s-1,co(W))):return 'internal'
        m=D+H0;Z=sq(E)+9*sq(H0)
        err=up(Y*m,2*M)+up(u(rt(Y),rt(Z))*m,2*M)+up(m*Z,6*M)
        base=min(u(mu,u(P,N))+u(rt(V),E),u(extconst(p,z),X))+err
        for a,h in opts:
            D0=max(0,K*M//h-st)
            Y0=max(0,Y-d(a,d(D0,D0)))
            span0=base+rt(up((r-a)*Y0,4*M))
            ext=d(c-1,d(a,co(W)))-2*u(s,span0)
            if ext<x:return 'exterior'+str((ext,X,W))
        return ''
    top=220000000
    why=test(top,top,initial=True)
    if why:return why
    low=0;high=30000000
    while high-low>10000:
        m=(high+low)//2
        if test(m,m)=='opposite':low=m
        else:high=m
    high+=50000
    why=test(high,high,end=True)
    if why:return why
    def visit(a,h):
        why=test(a,h)
        if not why:return 1
        if h-a<20000:return (why,a,h)
        m=(a+h)//2
        u=visit(a,m)
        if type(u)!=int:return u
        v=visit(m,h)
        if type(v)!=int:return v
        return u+v
    return visit(high,top)
def check(p,z,x,step=20000):
    z*=10**6;x*=10**6
    a=[max(z,v*10**6) for v in ([1000,980,960,940,920,900,795,795,590] if p==-4 else [1000,977,955,933,910,765,765,765,765])]
    rows=0;worst=0;n=0
    for i in range(1,9):
        f=[M]*i+a[i:]
        for j in range(a[i],M,step*1000):
            v=f.copy();v[i]=j
            w=v.copy();w[i]=min(j+step*1000,M)
            k=one(p,z,x,v,w)
            if type(k)!=int:return False,(i,j,k)
            worst=max(k,worst);rows+=1;n+=k
    return True,(rows,worst,n)
if __name__=="__main__":
    trig()
    for z,x in [(765,500),(780,530),(800,552),(825,585),(850,620),(875,645),(900,665),(935,710),(960,740)]:
        passed,t=check(-2,z,x)
        assert passed
        print("PASS",z,x,t)
